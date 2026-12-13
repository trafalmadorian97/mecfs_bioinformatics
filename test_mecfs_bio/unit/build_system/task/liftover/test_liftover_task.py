from pathlib import Path, PurePath

import polars as pl
import pytest
from polars.testing import assert_frame_equal

from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.liftover.chain_parsing import parse_chain
from mecfs_bio.build_system.task.liftover.liftover_task import LiftoverTask
from mecfs_bio.build_system.task.liftover.liftover_variants import (
    LiftoverColumns,
    LiftoverOptions,
    liftover_variants,
)
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.gwaslab_constants import GWASLAB_CHROM_COL
from mecfs_bio.constants.liftover_constants import (
    LIFTOVER_SRC_POS_COL,
    LIFTOVER_STATUS_COL,
)
from test_mecfs_bio.unit.build_system.task.liftover.liftover_fixtures import (
    TOY_CHAIN_TASK,
    TOY_CHAIN_WITH_X,
    frame,
    run_liftover,
    snv,
    source_meta,
    statuses,
    write_chain,
)


def test_multi_chromosome_source_matches_per_chromosome_function(
    tmp_path: Path,
) -> None:
    variants = frame(
        [snv(1, 220), snv(23, 150), snv(1, 101), snv(1, 155), snv(23, 120), snv(1, 301)]
    )
    options = LiftoverOptions(min_mapped_fraction=0.5)
    out = run_liftover(tmp_path, variants, options=options)
    segments = parse_chain(write_chain(tmp_path / "x.chain", TOY_CHAIN_WITH_X))
    expected = pl.concat(
        [
            liftover_variants(
                variants.filter(pl.col(GWASLAB_CHROM_COL) == chrom),
                segments,
                LiftoverColumns(),
                options,
            )
            for chrom in (1, 23)
        ]
    )
    assert out.height == 5
    assert_frame_equal(out, expected, check_row_order=False)


def test_output_meta_carries_destination_build_and_no_harmonization() -> None:
    task = LiftoverTask.create("lifted", FakeTask(source_meta("19")), TOY_CHAIN_TASK)
    assert task.meta.genome_build == "38"
    assert task.meta.harmonization_info is None


@pytest.mark.parametrize("build", [None, "38"])
def test_source_without_matching_build_is_refused(build: GenomeBuild | None) -> None:
    with pytest.raises(AssertionError):
        LiftoverTask.create("lifted", FakeTask(source_meta(build)), TOY_CHAIN_TASK)


def test_source_meta_without_build_field_is_refused() -> None:
    meta = ReferenceFileMeta(
        group="g",
        sub_group="s",
        sub_folder=PurePath("raw"),
        extension=".parquet",
        id="x",
    )
    with pytest.raises(AssertionError):
        LiftoverTask.create("lifted", FakeTask(meta), TOY_CHAIN_TASK)


def test_mapped_fraction_guard_fails(tmp_path: Path) -> None:
    with pytest.raises(AssertionError):
        run_liftover(tmp_path, frame([snv(1, 101), snv(1, 155)]))


def test_only_unsupported_chromosomes_fails(tmp_path: Path) -> None:
    with pytest.raises(AssertionError):
        run_liftover(tmp_path, frame([snv(25, 101), snv(25, 102)]))


def test_empty_source_fails(tmp_path: Path) -> None:
    with pytest.raises(AssertionError):
        run_liftover(tmp_path, frame([]))


def test_string_chromosomes_are_refused(tmp_path: Path) -> None:
    variants = frame([snv(1, 101)]).with_columns(
        pl.col(GWASLAB_CHROM_COL).cast(pl.String)
    )
    with pytest.raises(AssertionError):
        run_liftover(tmp_path, variants)


def test_keep_failed_keeps_status_column_in_single_file(tmp_path: Path) -> None:
    out = run_liftover(
        tmp_path,
        frame([snv(1, 101), snv(1, 155), snv(25, 1)]),
        options=LiftoverOptions(keep_failed=True, min_mapped_fraction=0.3),
    )
    assert sorted(statuses(out)) == ["mapped", "unmapped", "unsupported_chrom"]
    assert LIFTOVER_STATUS_COL in out.columns


def test_cross_chromosome_destination_collision_marks_both_rows(tmp_path: Path) -> None:
    # chr1 401 lifts to chr2 11 under allow_cross_chrom, as does the native chr2 11. They are
    # lifted in different per-chromosome calls, so only the Task can see the collision.
    out = run_liftover(
        tmp_path,
        frame([snv(1, 401), snv(2, 11), snv(1, 101)]),
        options=LiftoverOptions(
            allow_cross_chrom=True, keep_failed=True, min_mapped_fraction=0.3
        ),
    )
    by_source = dict(
        zip(out[LIFTOVER_SRC_POS_COL].to_list(), statuses(out), strict=True)
    )
    assert by_source == {
        401: "destination_collision",
        11: "destination_collision",
        101: "mapped",
    }


def test_cross_chromosome_lift_without_collision_succeeds(tmp_path: Path) -> None:
    out = run_liftover(
        tmp_path,
        frame([snv(1, 401), snv(1, 101)]),
        options=LiftoverOptions(allow_cross_chrom=True),
    )
    assert sorted(out[GWASLAB_CHROM_COL].to_list()) == [1, 2]
