"""
Diagram for the liftover documentation: an orientation error between two
assemblies. The old assembly pasted a piece of sequence in the wrong
orientation and so prints its reverse complement. The flanking sequence aligns
forward, but the piece aligns as a reverse block, so a base pair printed as G in
the old assembly is printed as C in the new one.

Adapted from the orientation-error figure of the liftover explainer.
"""

from pathlib import Path

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.diagram_file_meta import DiagramFileMeta
from mecfs_bio.build_system.task.typst_diagram_task import TypstDiagramTask
from mecfs_bio.build_system.task.typst_source import TypstSource

_SOURCE_PATH = Path(__file__).parent / "liftover_orientation_error.typ"

LIFTOVER_ORIENTATION_ERROR_DIAGRAM = TypstDiagramTask(
    meta=DiagramFileMeta(AssetId("liftover_orientation_error")),
    source=TypstSource(path=_SOURCE_PATH),
)
