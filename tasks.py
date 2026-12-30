"""
Repo-level commands.  Run with

pixi r invoke <task>

Note that when running tasks this way, underscores (_) in task names should be replaced with dashes (-)
"""

import datetime as _dt
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path, PurePath
from typing import TYPE_CHECKING

import yaml
from invoke import Context, task

from mecfs_bio.util.link_check_streak import (
    dump_state,
    load_state,
    read_lychee_report,
    update_streaks,
)
from mecfs_bio.util.subproc.rsync_output import is_permission_only_partial_transfer

if TYPE_CHECKING:
    from mecfs_bio.build_system.rebuilder.metadata_to_path.remap_globs import (
        StoreMove,
    )
    from mecfs_bio.build_system.rebuilder.metadata_to_path.remapping_meta_to_path import (
        PathRemapRule,
    )

NEW_UNIT_TEST_PATH = Path("test_mecfs_bio/unit")
SRC_PATH = Path("mecfs_bio")
TEST_PATH = Path("test_mecfs_bio")
DOCS_PATH = Path("docs")

USER_AGENT = '"Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36"'

PULL_FIGURE_SCRIPT_PATH = Path("mecfs_bio/figures/key_scripts/pull_figures.py")
PUBLISH_FIGURES_SCRIPT_PATH = Path("mecfs_bio/figures/key_scripts/publish_figures.py")

FIGS_PATH = Path("docs/_figs/")
FIGS_PATTERN = "_figs"


GITHUB_TOKEN_CONFIG = Path("gh_token_config.yaml")


# Default location for the streak-state file. The CI workflow downloads this
# from the prior run's artifact and uploads the updated copy after each run.
LINK_CHECK_STATE_PATH = Path("link_check_state.json")
LINK_CHECK_REPORT_PATH = Path("lychee_report.json")
LINK_CHECK_DEFAULT_THRESHOLD = 7

# Lychee flags shared by every link-checking task. Keep this in one place so
# the strict and streak-aware tasks stay in sync.
#   - 403 in --accept tolerates anti-bot systems.
#   - --cache-exclude-status 400..=999 means failure results are NOT cached,
#     so a previously-failing URL is always re-checked next run (essential
#     for streak recovery detection).
LYCHEE_SHARED_ARGS = (
    f"--insecure --cache "
    f"--accept 100..=103,200..=299,403 "
    f"--cache-exclude-status 400..=999 "
    f"--exclude {FIGS_PATTERN} "
    f"--user-agent {USER_AGENT}"
)


# helper


def _set_gh_token() -> None:
    if not GITHUB_TOKEN_CONFIG.exists():
        print(f"No github token file found at {GITHUB_TOKEN_CONFIG}")
        return
    with open(GITHUB_TOKEN_CONFIG) as infile:
        loaded = yaml.load(infile, Loader=yaml.FullLoader)
    assert "GH_TOKEN" in loaded
    print("setting github token environment variable")
    os.environ["GH_TOKEN"] = loaded["GH_TOKEN"]


def _set_use_gh_token() -> None:
    os.environ["HAVE_GH_TOKEN"] = "True"


# dev tasks
@task
def test(c: Context) -> None:
    print(
        "Running unit and integration tests with pytest, while skipping un-needed tests with testmon..."
    )
    cmd = f" python   -m pytest  --testmon --typeguard-packages={SRC_PATH}  {NEW_UNIT_TEST_PATH}"
    print(cmd)
    c.run(cmd, pty=True)


XDIST_MAX_WORKERS = 8
XDIST_THREADS_PER_WORKER = 2
# One worker per XDIST_THREADS_PER_WORKER usable cores, capped at 8 (the best worker count
# measured on a 16-core machine; 16 workers was slower than 8).
XDIST_WORKERS = max(
    1, min(XDIST_MAX_WORKERS, (os.process_cpu_count() or 1) // XDIST_THREADS_PER_WORKER)
)
# Without a cap, every xdist worker starts a full pool of BLAS/OpenMP/polars threads, and the
# workers oversubscribe the CPU.  Capping at 2 threads per worker made the full suite ~25% faster.
XDIST_THREAD_CAP_ENV = {
    var: str(XDIST_THREADS_PER_WORKER)
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_MAX_THREADS",
        "POLARS_MAX_THREADS",
    )
}


@task
def test_xdist(c: Context) -> None:
    """
    Like test, but distribute tests across parallel workers with pytest-xdist.
    """
    print(
        f"Running unit and integration tests with pytest on {XDIST_WORKERS} xdist workers, while skipping un-needed tests with testmon..."
    )
    cmd = f" python   -m pytest  --testmon -n {XDIST_WORKERS} --typeguard-packages={SRC_PATH}  {NEW_UNIT_TEST_PATH}"
    print(cmd)
    c.run(cmd, pty=True, env=XDIST_THREAD_CAP_ENV)


@task
def test_debug(c: Context) -> None:
    """
    Run tests with extra information printed.  Useful for debugging.
    """
    print("Running unit and integration tests with pytest...")
    cmd = f" python   -m pytest -s --typeguard-debug-instrumentation --typeguard-packages={SRC_PATH}  {NEW_UNIT_TEST_PATH}"
    print(cmd)
    c.run(cmd, pty=True)


@task
def format(c: Context) -> None:
    """
    Format code
    """
    print("Formatting with ruff...")
    c.run(" ruff format", pty=True)


@task
def formatcheck(c: Context) -> None:
    """
    Check for format errors
    """
    print("Checking format with black...")
    c.run(" ruff format --check .")


@task
def lintfix(c: Context) -> None:
    print("linting and applying lint auto-fixes using ruff...")
    c.run("  ruff check --fix --unsafe-fixes")


@task
def lintcheck(c: Context) -> None:
    print("linting using ruff...")
    c.run("ruff check")


@task
def typecheck(c: Context) -> None:
    """
    Check for type errors
    """
    print("Typechecking with ty...")
    c.run(
        f"ty check {SRC_PATH} {TEST_PATH} tasks.py docs_macros docs_hooks.py", pty=True
    )


@task
def spellcheck_docs(c: Context) -> None:
    """
    check docs for spelling errors
    Edit _typos.toml to add exceptions
    """
    print(
        f"Checking documentation spelling using typos... (Add exceptions to {DOCS_PATH}/_typos.toml)"
    )
    c.run(f"typos {DOCS_PATH}", pty=True)


@task
def spellcheck_src(c: Context) -> None:
    """
    check code for spelling errors
    Edit _typos.toml to add exceptions
    """
    print(
        f"Checking source spelling using typos... (Add exceptions to {SRC_PATH}/_typos.toml)"
    )
    c.run(f"typos {SRC_PATH}", pty=True)


@task
def checkimports(c: Context) -> None:
    """
    Use import linter to enforce architectural constraints
    """
    print("Checking architectural constraints using import-linter...")
    c.run("lint-imports", pty=True)


def _missing_init_dirs() -> list[Path]:
    return [
        d
        for d in sorted(SRC_PATH.rglob("*"))
        if d.is_dir() and d.name != "__pycache__" and not (d / "__init__.py").exists()
    ]


@task
def check_init_files(c: Context) -> None:
    """
    Verify that every directory under mecfs_bio/ contains an __init__.py.
    """
    print(f"Checking that every directory under {SRC_PATH}/ has an __init__.py...")
    missing = _missing_init_dirs()
    if missing:
        print("ERROR: The following directories are missing __init__.py:")
        for d in missing:
            print(f"  {d}")
        sys.exit(1)
    else:
        print("OK: all directories have __init__.py.")


@task
def fix_init_files(c: Context) -> None:
    """
    Add a blank __init__.py to any directory under mecfs_bio/ that is missing one.
    """
    print(f"Adding missing __init__.py files under {SRC_PATH}/...")
    missing = _missing_init_dirs()
    if missing:
        for d in missing:
            (d / "__init__.py").touch()
            print(f"  created {d / '__init__.py'}")
        print(f"Created {len(missing)} file(s).")
    else:
        print("Nothing to fix.")


ASSETS_PATH = SRC_PATH / "assets"


def _module_name(path: Path) -> str:
    parts = path.with_suffix("").parts
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join(parts)


@task
def check_asset_imports(c: Context) -> None:
    """
    Verify that every module under mecfs_bio/assets/ can be imported.

    Many Tasks assert their preconditions on construction, and asset modules construct
    Tasks at import time.  A refactoring that invalidates one of those preconditions
    surfaces here, rather than only when someone happens to import the affected module.
    """
    import importlib
    import time
    import traceback

    print(f"Checking that every module under {ASSETS_PATH}/ imports cleanly...")
    start = time.perf_counter()
    module_names = [_module_name(path) for path in sorted(ASSETS_PATH.rglob("*.py"))]
    failures: list[tuple[str, str]] = []
    for name in module_names:
        try:
            importlib.import_module(name)
        except Exception:
            failures.append((name, traceback.format_exc()))
    elapsed = time.perf_counter() - start
    print(f"Imported {len(module_names)} module(s) in {elapsed:.1f}s.")
    if failures:
        for name, formatted in failures:
            print(f"\n=== {name} ===\n{formatted}")
        print(f"ERROR: {len(failures)} module(s) failed to import:")
        for name, _ in failures:
            print(f"  {name}")
        sys.exit(1)
    else:
        print("OK: all asset modules import cleanly.")


# ty learns about attrs classes through dataclass_transform (PEP 681), which cannot
# express attrs' slots=True default.  Without an explicit slots=True, ty does not
# see that a field overrides an abstract property, and reports the class as abstract.
ATTRS_SLOTS_CHECK_PATHS = (SRC_PATH, Path("test_mecfs_bio"), Path("experiments"))
BARE_ATTRS_DECORATOR_PATTERN = re.compile(
    r"^\s*@(attrs\.)?(frozen|define|mutable)\b(?!\(.*\bslots=)", re.MULTILINE
)


@task
def check_attrs_slots(c: Context) -> None:
    """
    Verify that every attrs frozen/define decorator passes slots explicitly.

    Works around https://github.com/astral-sh/ty/issues/4591
    """
    print("Checking that attrs decorators pass slots explicitly...")
    offenders = [
        f"{path}:{text.count(chr(10), 0, match.start()) + 1}"
        for root in ATTRS_SLOTS_CHECK_PATHS
        for path in sorted(root.rglob("*.py"))
        for text in [path.read_text()]
        for match in BARE_ATTRS_DECORATOR_PATTERN.finditer(text)
    ]
    if offenders:
        print("ERROR: use @frozen(slots=True) / @define(slots=True) at:")
        for offender in offenders:
            print(f"  {offender}")
        sys.exit(1)
    else:
        print("OK: all attrs decorators pass slots explicitly.")


@task
def check_all_links(c: Context) -> None:
    """
    Check all links with lychee.

    Shared flags live in ``LYCHEE_SHARED_ARGS``. 403 is accepted to tolerate
    anti-bot systems.
    """
    print("Checking links with lychee...")
    c.run(f"lychee {LYCHEE_SHARED_ARGS} {SRC_PATH} {DOCS_PATH}")


@task(help={"threshold": "Consecutive failing runs required to fail the task."})
def check_all_links_with_streak(
    c: Context, threshold: int = LINK_CHECK_DEFAULT_THRESHOLD
) -> None:
    """
    Run lychee and update the per-URL consecutive-failure streak state.

    Behaves like ``check-all-links`` but only fails when a URL has been broken
    for ``threshold`` runs in a row. Transient single-day outages no longer
    fail the daily workflow.

    State is read from / written to ``link_check_state.json`` at the repo
    root. The CI workflow round-trips this file through an artifact between
    runs (see ``.github/workflows/check_links.yml``).
    """

    threshold = int(threshold)
    state_path = LINK_CHECK_STATE_PATH
    report_path = LINK_CHECK_REPORT_PATH

    print(
        f"Checking links with lychee (streak-aware, threshold={threshold} consecutive runs)..."
    )

    # --verbose is required for lychee to populate success_map in the JSON
    # report; without it we cannot tell ok URLs from URLs that simply weren't
    # seen this run. --no-progress keeps the CI log readable.
    cmd = (
        f"lychee {LYCHEE_SHARED_ARGS} "
        f"--format json --verbose --no-progress "
        f"--output {report_path} "
        f"{SRC_PATH} {DOCS_PATH}"
    )
    # lychee exits non-zero when any URL fails; we want the report regardless.
    c.run(cmd, warn=True)

    if not report_path.exists():
        print(f"ERROR: lychee did not produce a JSON report at {report_path}.")
        sys.exit(1)

    # read_lychee_report raises LycheeReportSchemaError on schema drift. We
    # let that propagate so a lychee upgrade that changes the report shape
    # surfaces as a loud CI failure rather than a silently-empty check.
    report = read_lychee_report(report_path)
    previous_state = load_state(state_path)
    result = update_streaks(
        report,
        previous_state,
        run_date=_dt.date.today(),
        threshold=threshold,
    )
    dump_state(state_path, result.new_state)

    print(
        f"\nlychee summary: total={report.total}, errors={report.errors}, "
        f"timeouts={report.timeouts}"
    )
    print(f"State written to {state_path} ({len(result.new_state)} URLs tracked).")

    if result.cleared:
        print(f"\nRecovered URLs (streak reset to 0): {len(result.cleared)}")
        for url in result.cleared:
            print(f"  {url}")

    if result.new_failures:
        print(f"\nNew failures this run (streak=1): {len(result.new_failures)}")
        for url in result.new_failures:
            print(f"  {url}")

    if result.all_failing:
        print(f"\nAll currently failing URLs ({len(result.all_failing)}):")
        for entry in result.all_failing:
            print(f"  streak={entry.streak:>3}  {entry.url}")

    if result.persistent_failures:
        print(
            f"\nERROR: {len(result.persistent_failures)} URL(s) have been failing for "
            f">= {threshold} consecutive runs and are likely permanently broken:"
        )
        for entry in result.persistent_failures:
            print(f"  streak={entry.streak:>3}  {entry.url}")
        sys.exit(1)

    print(
        f"\nOK: no URLs have crossed the {threshold}-run persistent-failure threshold."
    )


@task
def check_table_trailing_newlines(c: Context) -> None:
    """
    Added by Claude:
    Check that markdown docs ending with a table have at least one blank line after the table.

    The mkdocs-bibtex plugin breaks bibliography footnotes when a page ends with a
    markdown table and no trailing blank lines.
    """
    print(
        "Checking for markdown files ending with a table but missing trailing newlines..."
    )
    violations = []

    for md_file in sorted(DOCS_PATH.rglob("*.md")):
        content = md_file.read_text(encoding="utf-8")
        if not content:
            continue
        last_nonempty = next(
            (line for line in reversed(content.splitlines()) if line.strip()), None
        )
        if last_nonempty and last_nonempty.strip().startswith("|"):
            if not content.endswith("\n\n"):
                violations.append(md_file)

    if violations:
        print(
            "ERROR: The following markdown files end with a table but lack a trailing blank line.\n"
            "This breaks mkdocs-bibtex bibliography rendering. Add a blank line after the final table row."
        )
        for f in violations:
            print(f"  {f}")
        sys.exit(1)
    else:
        print("OK: all markdown files pass the table-trailing-newline check.")


@task
def fix_table_trailing_newlines(c: Context) -> None:
    """
    Added by Claude:
    Autofix markdown files that end with a table but lack a trailing blank line.
    See check_table_trailing_newlines for why this is needed.
    """
    print("Fixing markdown files ending with a table but missing trailing newlines...")
    fixed = []

    for md_file in sorted(DOCS_PATH.rglob("*.md")):
        content = md_file.read_text(encoding="utf-8")
        if not content:
            continue
        last_nonempty = next(
            (line for line in reversed(content.splitlines()) if line.strip()), None
        )
        if last_nonempty and last_nonempty.strip().startswith("|"):
            if not content.endswith("\n\n"):
                md_file.write_text(content.rstrip("\n") + "\n\n", encoding="utf-8")
                fixed.append(md_file)

    if fixed:
        print(f"Fixed {len(fixed)} file(s):")
        for f in fixed:
            print(f"  {f}")
    else:
        print("No files needed fixing.")


@task
def check_local_links(c: Context) -> None:
    """
    Check local links with lychee
    """
    print("Checking offline links with lychee...")
    cmd = f"lychee --exclude {FIGS_PATTERN}  --offline {SRC_PATH} {DOCS_PATH}"
    print(f"running {cmd}")
    c.run(cmd)


@task
def lint_actions(c: Context) -> None:
    print("Linting github actions...")
    cmd = "actionlint"
    print(f"running {cmd}")
    c.run(cmd)


@task(
    pre=[
        lintfix,
        format,
        spellcheck_docs,
        spellcheck_src,
        check_local_links,
        fix_table_trailing_newlines,
        checkimports,
        check_attrs_slots,
        # check_asset_imports, # skip: too slow to run in dev loop.  Can still run in CI
        # fix_init_files,
        typecheck,
        lint_actions,
        test_xdist,
    ]
)
def green(c: Context) -> None:
    pass


@task
def install_r_packages(c: Context) -> None:
    """
    Install R packages such as TwoSampleMR and LAVA
    """
    c.run("pixi r install-mr", pty=True)
    c.run("pixi r install-lava", pty=True)


### Figures and Documentation


@task()
def pfig(c: Context) -> None:
    """
    Pull figures from github to populate the _figs directory
    """
    c.run(f"python {PULL_FIGURE_SCRIPT_PATH}")


@task(
    help={
        "path": "Update one file relative to docs/_figs.",
        "asset_id": "Update all files produced by this registered figure task.",
        "publish": "Upload new blobs to GitHub and update the local manifest.",
    }
)
def update_figure(
    c: Context,
    path: str | None = None,
    asset_id: str | None = None,
    publish: bool = False,
) -> None:
    """
    Force a rebuild and refresh one figure in docs/_figs.

    Supply exactly one of --path or --asset-id. For example, run
    pixi r invoke update-figure --path liftover_chain_blocks.svg --publish
    and commit any manifest changes to share the update.
    """
    from invoke.exceptions import Exit

    from mecfs_bio.build_system.meta.asset_id import AssetId

    figure: PurePath | AssetId
    if path and asset_id is None:
        figure = PurePath(path)
    elif asset_id and path is None:
        figure = AssetId(asset_id)
    else:
        raise Exit("Supply exactly one of --path or --asset-id.", code=1)

    from mecfs_bio.figures.fig_constants import FIGURE_DIRECTORY
    from mecfs_bio.figures.figure_task_list import ALL_FIGURE_TASKS
    from mecfs_bio.figures.key_scripts.push_figures import push_figures
    from mecfs_bio.figures.key_scripts.regenerate_figures import FIGURE_EXPORTER
    from mecfs_bio.figures.key_scripts.update_figure import (
        FigureSelectionError,
        refresh_figure,
    )

    def publish_output(directory: Path) -> None:
        push_figures(fig_dir=directory)

    try:
        refresh_figure(
            figure=figure,
            tasks=ALL_FIGURE_TASKS,
            exporter=FIGURE_EXPORTER,
            fig_dir=FIGURE_DIRECTORY,
            publisher=publish_output if publish else None,
        )
    except FigureSelectionError as error:
        raise Exit(str(error), code=1) from error
    print(f"Updated {figure} in {FIGURE_DIRECTORY}.")
    if publish:
        print("Commit any changes to mecfs_bio/figures/figures_manifest.json.")


@task()
def publish_figures(c: Context) -> None:
    """
    Run the end-to-end figure-system workflow: generate any missing
    figures from ALL_FIGURE_TASKS, prune orphan manifest entries (after
    confirming no docs still reference them), then update the manifest
    and push new blobs to the GitHub release.
    """
    c.run(f"python {PUBLISH_FIGURES_SCRIPT_PATH}", pty=True)


@task
def serve_docs(
    c: Context,
    strict: bool = True,
    include_authors: bool = False,
    live_reload: bool = False,
) -> None:
    """
    Use mkdocs to serve documentation
    """
    if include_authors:
        _set_gh_token()
        _set_use_gh_token()
    cmd = " mkdocs serve "
    if strict:
        cmd += " --strict"
    if not live_reload:
        cmd += " --no-livereload"
    print("Serving documentation...")
    print(f"running {cmd}")
    c.run(cmd, pty=True)


@task(
    pre=[
        pfig,
    ]
)
def sdocs(c: Context, include_authors: bool = False) -> None:
    """
    Retrieve figures, then serve docs
    """
    serve_docs(c, include_authors=include_authors)


@task
def build_docs(c: Context) -> None:
    cmd = "mkdocs build --strict"
    print(f"running {cmd}")
    c.run(cmd)


### Asset store maintenance


# Metadata is deliberately not preserved: some asset stores live on mounts (for example
# Windows drives mounted in WSL) that reject utime and chmod, which makes a metadata
# preserving copy fail after the data has already been transferred.  Asset integrity is
# tracked by the build system's verifying trace, not by filesystem metadata.  --size-only
# then keeps a re-run cheap despite the missing timestamps.  Even so, rsync 3.5.x still
# reports the refused chmod of each new file and exits 23; _run_store_moves tolerates
# exactly that case, see the rsync_output module.
_RSYNC_ARGS = (
    "-r --size-only --no-perms --no-times --no-group --no-owner "
    "--human-readable --info=progress2"
)


def _dir_size(path: Path) -> str:
    result = subprocess.run(
        ["du", "-sh", str(path)], capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        return "unknown"
    return result.stdout.split("\t")[0]


def _run_store_moves(
    c: Context, moves: Sequence["StoreMove"], execute: bool
) -> set[PurePath]:
    """
    Print what each StoreMove in moves would do and, if execute, carry it out by copying
    with rsync, verifying the copy, and only then deleting the source.  Shared by
    migrate-asset-store and reconcile-globs so both move data with the same safeguards.

    Returns the prefixes whose data did not end up at the destination: those present under
    both roots, and those whose copy could not be verified.  reconcile-globs uses this to
    record failed subtrees where their data still is.  A prefix with no data at the source, or already at the
    destination, counts as done.  In a dry run nothing is moved and nothing is reported as
    failed.

    A subtree that is present under BOTH roots is reported and skipped: the two copies may
    have diverged, and picking a winner is not something this task should decide.
    """
    failed: set[PurePath] = set()
    planned: list[tuple[PurePath, Path, Path]] = []
    for move in moves:
        src = move.source_root / move.prefix
        dst = move.dest_root / move.prefix
        if src.exists() and dst.exists():
            print(
                f"  DIVERGED {move.prefix}: present under both {src} and {dst}.  "
                f"Skipping -- resolve by hand."
            )
            failed.add(move.prefix)
            continue
        if not src.exists():
            status = "already in place" if dst.exists() else "no data"
            print(f"  SKIP     {move.prefix}: {status}.")
            continue
        print(f"  MOVE     {move.prefix} ({_dir_size(src)}): {src} -> {dst}")
        planned.append((move.prefix, src, dst))

    if not planned:
        print("\nNo data to move.")
        return failed
    if not execute:
        print(f"\n{len(planned)} subtree(s) would be moved.  Re-run with --execute.")
        return failed

    for prefix, src, dst in planned:
        print(f"\nmoving {src} -> {dst}")
        dst.parent.mkdir(parents=True, exist_ok=True)
        copy = c.run(f'rsync {_RSYNC_ARGS} "{src}/" "{dst}/"', pty=True, warn=True)
        if copy.exited != 0 and not is_permission_only_partial_transfer(
            exit_code=copy.exited, output=copy.stdout
        ):
            print(
                f"REFUSING to delete {src}: rsync failed with exit code {copy.exited}."
            )
            failed.add(prefix)
            continue
        # Confirm the copy is complete before deleting anything.  A second pass that
        # reports no remaining transfers is the check.
        verify = c.run(
            f'rsync {_RSYNC_ARGS} --dry-run --itemize-changes "{src}/" "{dst}/"',
            hide=True,
        )
        remaining = [
            line for line in verify.stdout.splitlines() if line.startswith(("<", ">"))
        ]
        if remaining:
            print(
                f"REFUSING to delete {src}: {len(remaining)} file(s) still differ after "
                f"the copy.  First few: {remaining[:5]}"
            )
            failed.add(prefix)
            continue
        shutil.rmtree(src)
        print(f"moved and removed source {src}")
    return failed


@task(
    help={
        "execute": "Actually move data.  Without this the task only reports what it would do.",
        "reverse": "Move data back from the remap roots to the default asset root.  Run this BEFORE deleting a literal prefix from the config, since the task only knows about subtrees the config still declares.  To undo a glob, delete it and run reconcile-globs instead.",
        "only": "Restrict the run to configured prefixes containing this substring, so a large migration can be staged one subtree at a time without editing the config.",
        "glob": "Restrict the run to the recorded expansions of this exact glob pattern, as written in the config.",
    }
)
def migrate_asset_store(
    c: Context,
    execute: bool = False,
    reverse: bool = False,
    only: str | None = None,
    glob: str | None = None,
) -> None:
    """
    Reconcile the asset store on disk with the path_remap rules in
    default_runner_config.yaml, including the glob expansions recorded by reconcile-globs.

    Remapping where an asset lives does not invalidate its verifying trace, because traces
    are content hashes and carry no location.  Changing the config without moving the data
    does, however, hide the existing assets from the build system, which then rebuilds them
    at the new location while the old copy keeps occupying the disk.  This task performs
    that move.

    It is a dry run by default, since a single invocation can move tens of gigabytes.  Pass
    --execute to do the work, --only or --glob to stage a large migration one subtree at a
    time, or --reverse --execute to bring a subtree back to the default root.
    """
    # Imported here rather than at module scope because importing the default runner takes
    # ~1.5s and has side effects: it reads default_runner_config.yaml, logs it, and stats
    # the asset store to warn about unmigrated subtrees.  tasks.py is the entry point for
    # every repo command, so at module scope that noise and delay would land on unrelated
    # ones like `invoke format`.
    from mecfs_bio.analysis.runner.default_runner import (
        DEFAULT_RUNNER,
        GLOB_EXPANSIONS_PATH,
    )
    from mecfs_bio.build_system.rebuilder.metadata_to_path.remap_globs import (
        StoreMove,
        read_glob_expansions,
    )

    asset_root = DEFAULT_RUNNER.asset_root
    rules = DEFAULT_RUNNER.path_remap
    if not rules:
        print("No path_remap rules configured; nothing to migrate.")
        return
    _exit_if_remap_roots_unavailable(rules)

    print(f"default asset root: {asset_root}")
    print(f"mode: {'REVERSE (remap root -> default)' if reverse else 'remap'}")
    if not execute:
        print("DRY RUN -- pass --execute to actually move data.\n")
    if only is not None:
        print(f"restricted to prefixes containing: {only}")
    glob_prefixes: set[PurePath] | None = None
    if glob is not None:
        print(f"restricted to expansions of glob: {glob}")
        glob_prefixes = {
            prefix
            for expansion in read_glob_expansions(GLOB_EXPANSIONS_PATH)
            if expansion.pattern == glob
            for prefix in expansion.prefixes
        }

    moves = [
        StoreMove(
            prefix=prefix,
            source_root=rule.root if reverse else asset_root,
            dest_root=asset_root if reverse else rule.root,
        )
        for rule in rules
        for prefix in rule.prefixes
        if (only is None or only in str(prefix))
        and (glob_prefixes is None or prefix in glob_prefixes)
    ]
    failed = _run_store_moves(c, moves, execute=execute)
    if failed:
        print(f"\n{len(failed)} subtree(s) were not moved: {sorted(map(str, failed))}")
    if execute:
        print("\nDone.  Re-run without --execute to confirm the store is consistent.")


@task(
    help={
        "execute": "Actually move data and record the new expansions.  Without this the task only reports what it would do.",
    }
)
def reconcile_globs(c: Context, execute: bool = False) -> None:
    """
    Expand the globs in the path_remap section of default_runner_config.yaml into literal
    prefixes, move the data so that it matches, and record the expansions in the generated
    file read by the runner.

    Run it after adding, narrowing, widening or removing a glob, and periodically to pick
    up assets built since the last run, which land on the default root.  Removing a glob
    and reconciling moves its data back to the default root, so unlike a literal prefix
    there is no need to reverse-migrate first.

    It is a dry run by default.  A subtree whose move is skipped or fails stays recorded
    where its data actually is, so re-running after fixing the cause picks it up.
    """
    from mecfs_bio.analysis.runner.default_runner import (
        DEFAULT_RUNNER,
        GLOB_EXPANSIONS_PATH,
        get_path_remap_entries,
    )
    from mecfs_bio.build_system.rebuilder.metadata_to_path.remap_globs import (
        globs_from_config,
        plan_glob_reconcile,
        read_glob_expansions,
        rules_with_expansions,
        write_glob_expansions,
    )
    from mecfs_bio.build_system.rebuilder.metadata_to_path.remapping_meta_to_path import (
        PathRemapRule,
    )

    asset_root = DEFAULT_RUNNER.asset_root
    entries = get_path_remap_entries()
    literal_rules = PathRemapRule.tuple_from_config(entries)
    plan = plan_glob_reconcile(
        asset_root=asset_root,
        literal_rules=literal_rules,
        globs=globs_from_config(entries),
        previous=read_glob_expansions(GLOB_EXPANSIONS_PATH),
    )
    _exit_if_remap_roots_unavailable(
        rules_with_expansions(
            literal_rules=literal_rules, expansions=plan.previous + plan.expansions
        )
    )

    print(f"default asset root: {asset_root}")
    if not execute:
        print("DRY RUN -- pass --execute to actually move data.\n")
    for expansion in plan.expansions:
        print(
            f"glob {expansion.pattern} -> {expansion.root}: "
            f"{len(expansion.prefixes)} prefix(es)"
        )
    print()
    failed = _run_store_moves(c, plan.moves, execute=execute)
    if not execute:
        return
    write_glob_expansions(GLOB_EXPANSIONS_PATH, plan.expansions_after(failed))
    print(f"\nRecorded glob expansions in {GLOB_EXPANSIONS_PATH}.")
    if failed:
        print(
            f"{len(failed)} subtree(s) were not moved and stay recorded where their data "
            f"is: {sorted(map(str, failed))}"
        )


def _exit_if_remap_roots_unavailable(rules: Sequence["PathRemapRule"]) -> None:
    """
    Print the error and exit if any root in rules is missing, for example because the
    external drive is not mounted.

    Checked here as well as in the runner, and before rsync gets a chance to mkdir the
    destination.  Copying to an absent remap root would materialize it on the local disk,
    after which it exists and the runner's identical check passes forever, sending the
    very assets this task moves back onto the disk being relieved.
    """
    from mecfs_bio.build_system.runner.check_roots_available import (
        RemapRootUnavailableError,
        check_remap_roots_available,
    )

    try:
        check_remap_roots_available(rules)
    except RemapRootUnavailableError as error:
        print(error)
        sys.exit(1)


# initialization
@task(pre=[install_r_packages, pfig, green])
def init(c: Context) -> None:
    """
    Initial repo setup
    """
    pass
