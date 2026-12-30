import shutil
from collections.abc import Callable, Sequence
from pathlib import Path, PurePath
from tempfile import TemporaryDirectory

from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.figures.figure_exporter import AbstractFigureExporter
from mecfs_bio.figures.manifest_validation import find_orphan_paths


class FigureSelectionError(ValueError):
    """The requested figure does not identify a unique build output."""


def refresh_figure(
    figure: str,
    tasks: Sequence[Task],
    exporter: AbstractFigureExporter,
    fig_dir: Path,
    publisher: Callable[[Path], None] | None = None,
) -> None:
    """Export a single task or one file within its output, isolating local edits from publication."""
    path = PurePath(figure)
    if path.is_absolute() or ".." in path.parts or not path.parts:
        raise FigureSelectionError(
            f"Expected an asset ID or relative figure path, got {figure!r}"
        )
    matches = [
        task
        for task in tasks
        if task.asset_id == figure
        or not find_orphan_paths(paths=[path], tasks=[task], fig_dir=fig_dir)
    ]
    if len(matches) != 1:
        raise FigureSelectionError(
            f"Expected one registered task for {figure!r}, found {len(matches)}. "
            f"Use an asset ID or a path relative to {fig_dir}."
        )
    task = matches[0]
    with TemporaryDirectory() as temp:
        output = Path(temp) / "output"
        exporter.export([task], fig_dir=output)
        if figure != task.asset_id:
            source = output / path
            if not source.is_file():
                raise FigureSelectionError(f"{task.asset_id} did not produce {path}")
            selected = Path(temp) / "selected"
            (selected / path).parent.mkdir(parents=True, exist_ok=True)
            source.rename(selected / path)
            output = selected

        shutil.copytree(output, fig_dir, dirs_exist_ok=True)
        if publisher is not None:
            publisher(output)
