import shutil
from collections.abc import Callable, Sequence
from pathlib import Path, PurePath
from tempfile import TemporaryDirectory

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.figures.figure_exporter import AbstractFigureExporter
from mecfs_bio.figures.manifest_validation import find_orphan_paths


class FigureSelectionError(ValueError):
    """The requested figure does not identify a unique build output."""


def refresh_figure(
    figure: PurePath | AssetId,
    tasks: Sequence[Task],
    exporter: AbstractFigureExporter,
    fig_dir: Path,
    publisher: Callable[[Path], None] | None = None,
) -> None:
    """Export a single task or one file within its output, isolating local edits from publication."""
    if isinstance(figure, PurePath):
        if figure.is_absolute() or ".." in figure.parts or not figure.parts:
            raise FigureSelectionError(
                f"Expected a path relative to {fig_dir}, got {figure}"
            )
        matches = [
            task
            for task in tasks
            if not find_orphan_paths(paths=[figure], tasks=[task], fig_dir=fig_dir)
        ]
    else:
        matches = [task for task in tasks if task.asset_id == figure]
    if len(matches) != 1:
        raise FigureSelectionError(
            f"Expected one registered task for {figure}, found {len(matches)}."
        )
    task = matches[0]
    with TemporaryDirectory() as temp:
        output = Path(temp) / "output"
        exporter.export([task], fig_dir=output)
        if isinstance(figure, PurePath):
            source = output / figure
            if not source.is_file():
                raise FigureSelectionError(f"{task.asset_id} did not produce {figure}")
            selected = Path(temp) / "selected"
            (selected / figure).parent.mkdir(parents=True, exist_ok=True)
            source.rename(selected / figure)
            output = selected

        shutil.copytree(output, fig_dir, dirs_exist_ok=True)
        if publisher is not None:
            publisher(output)
