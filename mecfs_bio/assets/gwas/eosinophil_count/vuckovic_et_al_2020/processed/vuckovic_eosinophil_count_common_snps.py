"""Keep common variants successfully harmonised by the GWAS Catalog for GCST90002381."""

from mecfs_bio.assets.gwas.eosinophil_count.vuckovic_et_al_2020.raw.vuckovic_eosinophil_count_raw import (
    VUCKOVIC_EOSINOPHIL_COUNT_RAW,
)
from mecfs_bio.build_system.task.dataframe_output import ParquetOutFormat
from mecfs_bio.build_system.task.gwaslab.gwaslab_create_sumstats_task import (
    GWASLabColumnSpecifiers,
)
from mecfs_bio.build_system.task.pipe_dataframe_task import PipeDataFrameTask
from mecfs_bio.build_system.task.pipes.filter_rows_by_min_in_col import (
    FilterRowsByMinInCol,
)
from mecfs_bio.build_system.task.pipes.filter_rows_by_value import FilterRowsByValue
from mecfs_bio.constants.gwas_ssf_constants import (
    GWAS_SSF_BETA_COL,
    GWAS_SSF_CHROM_COL,
    GWAS_SSF_EFFECT_ALLELE_COL,
    GWAS_SSF_EFFECT_ALLELE_FREQ_COL,
    GWAS_SSF_OTHER_ALLELE_COL,
    GWAS_SSF_POS_COL,
    GWAS_SSF_SE_COL,
)

# This pre-SSF file carries the original variant_id alongside the harmonised rsid.
VUCKOVIC_BLOOD_COUNT_FORMAT = GWASLabColumnSpecifiers(
    rsid="rsid",
    chrom=GWAS_SSF_CHROM_COL,
    pos=GWAS_SSF_POS_COL,
    ea=GWAS_SSF_EFFECT_ALLELE_COL,
    nea=GWAS_SSF_OTHER_ALLELE_COL,
    beta=GWAS_SSF_BETA_COL,
    se=GWAS_SSF_SE_COL,
    eaf=GWAS_SSF_EFFECT_ALLELE_FREQ_COL,
    p="p_value",
    # Preserve significance for extreme associations where p_value underflows.
    mlog10p="MLOG10P",
    info="INFO",
)

VUCKOVIC_EOSINOPHIL_COUNT_COMMON_SNPS = PipeDataFrameTask.create(
    source_task=VUCKOVIC_EOSINOPHIL_COUNT_RAW,
    asset_id="vuckovic_et_al_2020_eosinophil_count_common_snps",
    pipes=[
        # Successful codes in section 5 of the Catalog harmonisation report.
        # https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002381/harmonised/GCST90002381.running.log
        FilterRowsByValue(target_column="hm_code", valid_values=[5, 6, 10, 11, 12, 13]),
        FilterRowsByMinInCol(col="MA_FREQ", min_value=0.01),
        VUCKOVIC_BLOOD_COUNT_FORMAT.get_selection_pipe(),
    ],
    out_format=ParquetOutFormat(),
    backend="polars",
)
