from collections.abc import Sequence
from pathlib import Path, PurePath

import pytest

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.diagram_file_meta import DiagramFileMeta
from mecfs_bio.build_system.meta.plot_meta import GWASPlotDirectoryMeta
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.figures.figure_exporter import AbstractFigureExporter
from mecfs_bio.figures.key_scripts.update_figure import (
    FigureSelectionError,
    refresh_figure,
)
from mecfs_bio.figures.manifest import scan_figure_dir

DIAGRAM = FakeTask(meta=DiagramFileMeta(AssetId("diagram")))
PLOTS = FakeTask(
    meta=GWASPlotDirectoryMeta(trait="t", project="p", id=AssetId("plots"))
)


class _Exporter(AbstractFigureExporter):
    def export(self, to_export: Sequence[Task], fig_dir: Path) -> None:
        (task,) = to_export
        fig_dir.mkdir()
        if task == DIAGRAM:
            (fig_dir / "diagram.svg").write_text("fresh")
        else:
            assert task == PLOTS
            (fig_dir / "plots").mkdir()
            for name in ["a.png", "b.png"]:
                (fig_dir / "plots" / name).write_text("fresh")


def test_refresh_existing_file(tmp_path: Path) -> None:
    diagram = tmp_path / "diagram.svg"
    diagram.write_text("old")
    refresh_figure(
        figure=PurePath("diagram.svg"),
        tasks=[DIAGRAM, PLOTS],
        exporter=_Exporter(),
        fig_dir=tmp_path,
    )
    assert diagram.read_text() == "fresh"


@pytest.mark.parametrize("figure", [AssetId("plots"), PurePath("plots/a.png")])
def test_publish_only_selected_outputs(
    tmp_path: Path, figure: PurePath | AssetId
) -> None:
    plots = tmp_path / "plots"
    plots.mkdir()
    (plots / "stale.png").write_text("stale")
    (plots / "b.png").write_text("draft")
    published: list[PurePath] = []

    def publish(directory: Path) -> None:
        published.extend(scan_figure_dir(directory).figures)

    refresh_figure(
        figure=figure,
        tasks=[DIAGRAM, PLOTS],
        exporter=_Exporter(),
        fig_dir=tmp_path,
        publisher=publish,
    )
    assert (plots / "a.png").read_text() == "fresh"
    assert (plots / "stale.png").read_text() == "stale"
    if figure == PLOTS.asset_id:
        assert published == [PurePath("plots/a.png"), PurePath("plots/b.png")]
        assert (plots / "b.png").read_text() == "fresh"
    else:
        assert published == [PurePath("plots/a.png")]
        assert (plots / "b.png").read_text() == "draft"


@pytest.mark.parametrize(
    "figure",
    [
        AssetId("unknown"),
        AssetId("plots/a.png"),
        PurePath("plots"),
        PurePath("plots/../diagram.svg"),
        PurePath("plots/missing.png"),
        AssetId("diagram"),
    ],
)
def test_invalid_or_ambiguous_selection(
    tmp_path: Path, figure: PurePath | AssetId
) -> None:
    with pytest.raises(FigureSelectionError):
        refresh_figure(
            figure=figure,
            tasks=[DIAGRAM, DIAGRAM, PLOTS],
            exporter=_Exporter(),
            fig_dir=tmp_path,
            publisher=lambda _: pytest.fail("Unexpected publish"),
        )
    assert not list(tmp_path.iterdir())
