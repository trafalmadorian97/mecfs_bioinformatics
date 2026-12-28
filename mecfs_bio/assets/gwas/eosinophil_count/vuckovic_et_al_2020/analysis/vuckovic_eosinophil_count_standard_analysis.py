"""Standard analysis of the UK Biobank eosinophil count GWAS from Vuckovic et al. (2020)."""

from mecfs_bio.asset_generator.concrete_standard_analysis_task_generator import (
    concrete_standard_analysis_generator_assume_already_has_rsid,
)
from mecfs_bio.assets.gwas.eosinophil_count.vuckovic_et_al_2020.processed.vuckovic_eosinophil_count_common_snps import (
    VUCKOVIC_BLOOD_COUNT_FORMAT,
    VUCKOVIC_EOSINOPHIL_COUNT_COMMON_SNPS,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_genetic_corr_by_ct_ldsc_task import (
    QuantPhenotype,
)

# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002381/harmonised/GCST90002381.h.tsv.gz-meta.yaml
VUCKOVIC_EOSINOPHIL_COUNT_SAMPLE_SIZE = 408_112

VUCKOVIC_EOSINOPHIL_COUNT_STANDARD_ANALYSIS = (
    concrete_standard_analysis_generator_assume_already_has_rsid(
        base_name="vuckovic_et_al_2020_eosinophil_count",
        raw_gwas_data_task=VUCKOVIC_EOSINOPHIL_COUNT_COMMON_SNPS,
        fmt=VUCKOVIC_BLOOD_COUNT_FORMAT,
        sample_size=VUCKOVIC_EOSINOPHIL_COUNT_SAMPLE_SIZE,
        phenotype_info_for_ldsc=QuantPhenotype(),
    )
)
