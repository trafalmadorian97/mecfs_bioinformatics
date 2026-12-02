"""
The deCODE SomaScan database as a ProteinStudy. Assays are identified by SomaScan sequence id in
dash form (e.g. 10076-1).

deCODE's N varies by variant, so each assay's N is the median of its per-variant N over the
requested rows, broadcast to every row, matching DecodeProteinHeritabilityTask.
"""

from collections.abc import Sequence

import numpy as np
from attrs import frozen

from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.batched_protein_ldsc.decode_protein_heritability_task import (
    read_decode_protein_stats,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.heritability_common import (
    read_table,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    AssayBatch,
    ProteinStudy,
    assert_known_assays,
    broadcast_assay_n,
)
from mecfs_bio.build_system.task.decode_database.build_decode_somascan_protein_task import (
    BuildDecodeSomascanProteinTask,
)
from mecfs_bio.build_system.task.protein_coloc.decode_gene_coords_reader import (
    DecodeGeneCoordsReader,
)
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval


@frozen(slots=True)
class DecodeProteinStudy(ProteinStudy):
    """
    protein_tasks: the per-assay deCODE directories, whose slim files are row-aligned to
        index_task.
    index_task: the deCODE HapMap3 variant index.
    gene_coords_task: the MAGMA GRCh38 gene-location table.
    """

    protein_tasks: tuple[BuildDecodeSomascanProteinTask, ...]
    index_task: Task
    gene_coords_task: Task

    @property
    def study_name(self) -> str:
        return "decode"

    @property
    def genome_build(self) -> GenomeBuild:
        return "38"

    def deps(self) -> list[Task]:
        return [*self.protein_tasks, self.index_task, self.gene_coords_task]

    def assay_to_uniprot(self) -> dict[str, str]:
        return {
            str(t.protein.seq_id): str(t.protein.uniprot) for t in self.protein_tasks
        }

    def read_assays(
        self, assay_ids: Sequence[str], row_pos: np.ndarray, fetch: Fetch
    ) -> AssayBatch:
        by_seq_id = {str(t.protein.seq_id): t for t in self.protein_tasks}
        assert_known_assays(assay_ids, set(by_seq_id))
        stats = [
            read_decode_protein_stats(by_seq_id[a], row_pos, fetch) for a in assay_ids
        ]
        z = np.column_stack([s.z for s in stats])
        n = broadcast_assay_n([s.n.median for s in stats], row_pos.shape[0])
        return AssayBatch(z=z, n=n)

    def gene_windows(self, fetch: Fetch) -> dict[str, GenomicInterval]:
        reader = DecodeGeneCoordsReader(
            proteins=tuple(t.protein for t in self.protein_tasks)
        )
        return {
            str(pid): iv
            for pid, iv in reader(read_table(self.gene_coords_task, fetch)).items()
        }
