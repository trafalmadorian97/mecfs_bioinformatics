"""
Histogram of one numeric column of a dataframe asset, saved as a byte-reproducible SVG.
"""

from pathlib import Path
from typing import Self

import numpy as np
import polars as pl
import structlog
from attrs import frozen
from matplotlib.figure import Figure

from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.plot_file_meta import GWASPlotFileMeta
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import GeneratingTask, Task
from mecfs_bio.build_system.task.pipes.data_processing_pipe import DataProcessingPipe
from mecfs_bio.build_system.task.pipes.identity_pipe import IdentityPipe
from mecfs_bio.build_system.task.task_util import produces_dataframe
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.util.plotting.save_fig import save_reproducible_svg

logger = structlog.get_logger()

_SVG_EXTENSION = ".svg"
_BAR_COLOR = "#257de0"
_SURFACE_COLOR = "#ffffff"
_SECONDARY_INK = "#666666"
_GRIDLINE_COLOR = "#e7e7e7"
_AXIS_COLOR = "#c2c2c2"


@frozen(slots=True)
class HistogramConfig:
    """
    column: the numeric column to plot.
    x_label: x-axis label.
    title: figure title, or None for no title.
    bins: number of equal-width bins spanning the finite values.
    reference_lines: x positions of dashed vertical reference lines.
    """

    column: str
    x_label: str
    title: str | None = None
    bins: int = 40
    reference_lines: tuple[float, ...] = ()

    def __attrs_post_init__(self) -> None:
        assert self.bins >= 1, f"bins must be positive, got {self.bins}"


@frozen(slots=True)
class DataFrameHistogramTask(GeneratingTask):
    """
    pipe is applied to the source table before the column is read. Null, NaN and infinite values
    are left out; the panel states how many values it shows and their median.
    """

    meta: GWASPlotFileMeta
    source_task: Task
    config: HistogramConfig
    pipe: DataProcessingPipe = IdentityPipe()

    @property
    def deps(self) -> list[Task]:
        return [self.source_task]

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> FileAsset:
        values = _read_finite_values(
            self.source_task, pipe=self.pipe, column=self.config.column, fetch=fetch
        )
        fig = _histogram_figure(values, self.config)
        out_path = scratch_dir / f"{self.meta.asset_id}{self.meta.extension}"
        save_reproducible_svg(fig, out_path, salt=self.meta.asset_id)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        source_task: Task,
        config: HistogramConfig,
        pipe: DataProcessingPipe = IdentityPipe(),
    ) -> Self:
        source_meta = source_task.meta
        assert isinstance(source_meta, ResultTableMeta), (
            f"source {source_task.asset_id} must be a ResultTableMeta table, "
            f"got {type(source_meta).__name__}"
        )
        assert produces_dataframe(source_task), (
            f"source {source_task.asset_id} must declare a DataFrameReadSpec"
        )
        return cls(
            meta=GWASPlotFileMeta(
                trait=source_meta.trait,
                project=source_meta.project,
                extension=_SVG_EXTENSION,
                id=AssetId(asset_id),
            ),
            source_task=source_task,
            config=config,
            pipe=pipe,
        )


def _read_finite_values(
    source_task: Task, *, pipe: DataProcessingPipe, column: str, fetch: Fetch
) -> np.ndarray:
    """(V,) float. The finite values of column, in table order."""
    frame = (
        pipe.process(
            scan_dataframe_asset(fetch(source_task.asset_id), meta=source_task.meta)
        )
        .select(column)
        .collect()
        .to_polars()
    )
    values = frame[column].cast(pl.Float64).to_numpy()
    finite = values[np.isfinite(values)]
    assert finite.size > 0, (
        f"column {column} of {source_task.asset_id} has no finite values"
    )
    if finite.size < values.size:
        logger.info(
            "histogram leaves out non-finite values",
            column=column,
            n_left_out=values.size - finite.size,
            n_plotted=finite.size,
        )
    return finite


def _histogram_figure(values: np.ndarray, config: HistogramConfig) -> Figure:
    """values: (V,) float, all finite."""
    fig = Figure(figsize=(6.0, 4.0), layout="constrained", facecolor=_SURFACE_COLOR)
    ax = fig.add_subplot()
    ax.hist(
        values,
        bins=config.bins,
        color=_BAR_COLOR,
        edgecolor=_SURFACE_COLOR,
        linewidth=1.0,
        zorder=2,
    )
    for x in config.reference_lines:
        ax.axvline(x, color=_SECONDARY_INK, linestyle="--", linewidth=1.0, zorder=3)
    ax.text(
        0.02,
        0.97,
        f"n = {values.size}\nmedian = {np.median(values):.2f}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        color=_SECONDARY_INK,
    )
    ax.set_xlabel(config.x_label, color=_SECONDARY_INK)
    ax.set_ylabel("Count", color=_SECONDARY_INK)
    if config.title is not None:
        ax.set_title(config.title)
    ax.grid(axis="y", color=_GRIDLINE_COLOR, linewidth=0.8, zorder=0)
    ax.tick_params(colors=_SECONDARY_INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color(_AXIS_COLOR)
    return fig
