from pathlib import Path
from typing import Literal, Mapping, Union

import matplotlib
import matplotlib.figure
from plotly.graph_objs import Figure


def normalize_filename(filename: str) -> str:
    return filename.replace("/", "_").replace(" ", "_")


PlotlyWriteMode = Literal["cdn"]

MatplotLibFormat = Literal["png", "pdf", "svg"]


def write_plots_to_dir(
    path: Path,
    plots: Mapping[str, Union[Figure, matplotlib.figure.Figure]],
    plotly_js_mode: bool | PlotlyWriteMode = "cdn",
    plotly_mathjax_mode: bool | PlotlyWriteMode = False,
    matplotlib_format: MatplotLibFormat = "png",
) -> None:
    path.mkdir(exist_ok=True, parents=True)
    for name, plot in plots.items():
        if isinstance(plot, Figure):
            target = str(path / normalize_filename(name)) + ".html"
            plot.write_html(
                target,
                include_plotlyjs=plotly_js_mode,
                include_mathjax=plotly_mathjax_mode,
            )
            print(f"wrote to {target}")
        elif isinstance(plot, matplotlib.figure.Figure) and matplotlib_format == "png":
            target = str(path / normalize_filename(name)) + ".png"
            plot.savefig(target)
            print(f"wrote to {target}")

        elif isinstance(plot, matplotlib.figure.Figure) and matplotlib_format == "svg":
            target = str(path / normalize_filename(name)) + ".svg"
            plot.savefig(target)
            print(f"wrote to {target}")
        else:
            raise TypeError(f"plot type {type(plot)} not supported")


def save_reproducible_svg(
    fig: matplotlib.figure.Figure, out_path: Path, salt: str
) -> None:
    """
    Save fig as an SVG whose bytes depend only on the figure and salt.

    Text is written as paths (svg.fonttype = path), so the SVG renders identically without the
    fonts installed.

    By default, matplotlib's SVG output differs from run to run even when the figure is
    unchanged, for two reasons. First, it records the creation date in the file's metadata.
    Second, the ids it gives to reusable elements (glyphs, clip paths, markers) are hashes that
    mix in a random value drawn afresh on every save. Byte-level changes like these would make
    an unchanged figure look new to anything that compares file contents, such as the figures
    manifest. This omits the date (metadata Date = None) and replaces the random value with
    salt (svg.hashsalt). Pass a salt unique to the figure, such as its asset id, so ids stay
    distinct when several SVGs are inlined into one HTML page.
    """
    with matplotlib.rc_context({"svg.fonttype": "path", "svg.hashsalt": salt}):
        fig.savefig(out_path, format="svg", metadata={"Date": None})
