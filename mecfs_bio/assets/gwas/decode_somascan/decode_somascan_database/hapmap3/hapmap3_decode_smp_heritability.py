"""
Per-protein LDSC heritability over the HapMap3 deCODE SomaScan SMP database: all-variants and
cis-excluded heritability for every assay, with the 1000 Genomes European LD-score reference
(the Icelandic cohort is of European ancestry) and gene coordinates from the MAGMA GRCh38 table.
"""

import narwhals

from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_database_protein_files import (
    HAPMAP_3_DECODE_SMP_DATABASE,
)
from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_index import (
    HAPMAP_3_DECODE_SMP_INDEX,
)
from mecfs_bio.assets.reference_data.linkage_disequilibrium_score_reference_data.extracted.eur_ld_scores_thousand_genomes_phase_3_v1_consolidated import (
    THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE,
)
from mecfs_bio.assets.reference_data.magma_gene_locations.processed.magma_entrez_gene_locations_data_build_38_unzipped import (
    MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_38_EXTRACTED,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.decode_protein_heritability_task import (
    DecodeProteinHeritabilityTask,
)
from mecfs_bio.build_system.task.dataframe_output import (
    ParquetOutFormat,
    ParquetWriteOptions,
)
from mecfs_bio.build_system.task.pipe_dataframe_task import PipeDataFrameTask
from mecfs_bio.build_system.task.pipes.attenuation_ratio_pipe import (
    AttenuationRatioPipe,
)
from mecfs_bio.build_system.task.pipes.cast_pipe import CastPipe
from mecfs_bio.build_system.task.pipes.cast_to_float32_pipe import (
    CastFloatsToFloat32Pipe,
)
from mecfs_bio.build_system.task.pipes.compute_p_from_beta_se import (
    ComputePFromBetaSEPipeIfNeeded,
)
from mecfs_bio.build_system.task.pipes.drop_col_pipe import DropColPipe
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.sort_pipe import SortPipe
from mecfs_bio.constants.decode_somascan_constants import (
    DECODE_H2_N_P05_COL,
    DECODE_H2_N_P95_COL,
    DECODE_H2_PROTEIN_ID_COL,
)
from mecfs_bio.constants.protein_ldsc_constants import (
    PROTEIN_H2_GENE_COL,
    PROTEIN_H2_H2_COL,
    PROTEIN_H2_H2_SE_COL,
    PROTEIN_H2_INTERCEPT_COL,
    PROTEIN_H2_LAMBDA_GC_COL,
    PROTEIN_H2_MEAN_CHI2_COL,
    PROTEIN_H2_N_SNPS_COL,
)

HAPMAP_3_DECODE_SMP_HERITABILITY = DecodeProteinHeritabilityTask.create(
    asset_id="decode_somascan_smp_heritability_hapmap_3",
    protein_tasks=HAPMAP_3_DECODE_SMP_DATABASE.protein_tasks,
    index_task=HAPMAP_3_DECODE_SMP_INDEX,
    ld_scores_task=THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE,
    gene_coords_task=MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_38_EXTRACTED,
)

HAPMAP_3_DECODE_SMP_HERITABILITY_FIGURE_TABLE = PipeDataFrameTask.create(
    asset_id="decode_somascan_smp_heritability_hapmap_3_display_table",
    source_task=HAPMAP_3_DECODE_SMP_HERITABILITY,
    pipes=[
        CastPipe(
            target_column=PROTEIN_H2_N_SNPS_COL,
            type=narwhals.Int32(),
            new_col_name=PROTEIN_H2_N_SNPS_COL,
        ),
        ComputePFromBetaSEPipeIfNeeded(
            p_col="p",
            se_col=PROTEIN_H2_H2_SE_COL,
            beta_col=PROTEIN_H2_H2_COL,
        ),
        AttenuationRatioPipe(
            mean_chi_col=PROTEIN_H2_MEAN_CHI2_COL,
            intercept_col=PROTEIN_H2_INTERCEPT_COL,
        ),
        DropColPipe([PROTEIN_H2_LAMBDA_GC_COL]),
        DropColPipe([DECODE_H2_N_P05_COL, DECODE_H2_N_P95_COL]),
        RenameColPipe(old_name=PROTEIN_H2_GENE_COL, new_name="protein"),
        RenameColPipe(old_name=DECODE_H2_PROTEIN_ID_COL, new_name="assay_id"),
        CastFloatsToFloat32Pipe(
            cols_to_exclude=["p"]
        ),  # the input data for PPP LDSC is float32, so it is reasonable to cast the output to float32 as well
        SortPipe(
            by="p",
        ),
    ],
    out_format=ParquetOutFormat(
        write_options=ParquetWriteOptions(
            compression="zstd",
            compression_level=22,
            byte_stream_split_floats=True,
        )
    ),
    backend="polars",
)
