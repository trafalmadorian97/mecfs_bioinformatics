"""The UKB-PPP Olink database as a ProteinStudy. Assays are identified by Olink id (OID)."""

from collections.abc import Sequence

import numpy as np
from attrs import frozen

from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.batched_protein_ldsc.gene_coords import (
    read_gene_coords,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.heritability_common import (
    read_table,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.ppp_protein_rg_task import (
    read_ppp_protein_z,
    read_ppp_sample_sizes,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    AssayBatch,
    ProteinStudy,
    assert_known_assays,
    broadcast_assay_n,
)
from mecfs_bio.build_system.task.ppp_database.build_slim_protein_parquet_task import (
    BuildSlimProteinParquetTask,
)
from mecfs_bio.build_system.task.ppp_database.protein_sample_size_task import (
    PppProteinSampleSizeTask,
)
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval


@frozen(slots=True)
class PppProteinStudy(ProteinStudy):
    """
    protein_tasks: the slim per-protein BETA/SE files, row-aligned to index_task.
    index_task: the HapMap3 PPP variant index.
    sample_size_task: the per-protein N table; each protein's N is constant across variants.
    gene_coords_task: the extracted Sun et al. 2023 ST3 sheet (hg38 gene coordinates).
    """

    protein_tasks: tuple[BuildSlimProteinParquetTask, ...]
    index_task: Task
    sample_size_task: PppProteinSampleSizeTask
    gene_coords_task: Task

    @property
    def study_name(self) -> str:
        return "ppp"

    @property
    def genome_build(self) -> GenomeBuild:
        return "38"

    def deps(self) -> list[Task]:
        return [
            *self.protein_tasks,
            self.index_task,
            self.sample_size_task,
            self.gene_coords_task,
        ]

    def assay_to_uniprot(self) -> dict[str, str]:
        return {str(t.protein.oid): t.protein.uniprot for t in self.protein_tasks}

    def read_assays(
        self, assay_ids: Sequence[str], row_pos: np.ndarray, fetch: Fetch
    ) -> AssayBatch:
        by_oid = {str(t.protein.oid): t for t in self.protein_tasks}
        assert_known_assays(assay_ids, set(by_oid))
        sample_sizes = read_ppp_sample_sizes(self.sample_size_task, fetch)
        tasks = [by_oid[a] for a in assay_ids]
        z = np.column_stack([read_ppp_protein_z(t, row_pos, fetch) for t in tasks])
        n = broadcast_assay_n(
            [float(sample_sizes[t.protein.synid]) for t in tasks], row_pos.shape[0]
        )
        return AssayBatch(z=z, n=n)

    def gene_windows(self, fetch: Fetch) -> dict[str, GenomicInterval]:
        coords = read_gene_coords(read_table(self.gene_coords_task, fetch))
        own = self.assay_to_uniprot()
        return {str(oid): iv for oid, iv in coords.items() if str(oid) in own}
