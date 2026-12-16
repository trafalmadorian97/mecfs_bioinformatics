"""
Diagram for the liftover documentation: one forward chain with two ungapped
blocks. A variant inside a block maps to the destination; a variant in the gap
between blocks aligns to nothing and cannot be lifted.

Adapted from the chain figure of the liftover explainer, with the labels
specific to the liftover Task and the chain file format removed.
"""

from pathlib import Path

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.diagram_file_meta import DiagramFileMeta
from mecfs_bio.build_system.task.typst_diagram_task import TypstDiagramTask
from mecfs_bio.build_system.task.typst_source import TypstSource

_SOURCE_PATH = Path(__file__).parent / "liftover_chain_blocks.typ"

LIFTOVER_CHAIN_BLOCKS_DIAGRAM = TypstDiagramTask(
    meta=DiagramFileMeta(AssetId("liftover_chain_blocks")),
    source=TypstSource(path=_SOURCE_PATH),
)
