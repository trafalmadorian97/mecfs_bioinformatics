"""
Task that renders a matplotlib figure into an SVG diagram asset.
"""

from pathlib import Path
from typing import Protocol

from attrs import frozen
from matplotlib.figure import Figure

from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.diagram_file_meta import (
    DIAGRAM_EXTENSION,
    DiagramFileMeta,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import GeneratingTask, Task
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.util.plotting.save_fig import save_reproducible_svg


class FigureBuilder(Protocol):
    """
    Anything that can construct a complete matplotlib figure from scratch.

    build should create the figure with matplotlib.figure.Figure rather than
    pyplot, so that no figure is left registered in pyplot's global state.
    """

    def build(self) -> Figure: ...


@frozen(slots=True)
class MatplotlibDiagramTask(GeneratingTask):
    """
    Builds a matplotlib figure and saves it as a byte-reproducible SVG diagram
    (see save_reproducible_svg).
    """

    meta: DiagramFileMeta
    figure: FigureBuilder

    @property
    def deps(self) -> list[Task]:
        return []

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> FileAsset:
        out_path = scratch_dir / (self.meta.asset_id + DIAGRAM_EXTENSION)
        fig = self.figure.build()
        save_reproducible_svg(fig, out_path, salt=self.meta.asset_id)
        return FileAsset(out_path)
