from mecfs_bio.asset_generator.concrete_standard_analysis_task_generator import (
    concrete_standard_analysis_generator_assume_already_has_rsid,
)
from mecfs_bio.assets.gwas.c_reactive_protein.said_et_al.raw.raw_crp_gwas_data import (
    SAID_CRP_EUR_DATA_RAW,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_create_sumstats_task import (
    GWASLabColumnSpecifiers,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_genetic_corr_by_ct_ldsc_task import (
    QuantPhenotype,
)

# European sample size from the GWAS Catalog metadata for the harmonised file.
# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90029001-GCST90030000/GCST90029070/harmonised/35459240-GCST90029070-EFO_0004458.h.tsv.gz-meta.yaml
SAID_ET_AL_EUR_CRP_SAMPLE_SIZE = 575_531

SAID_ET_AL_EUR_CRP_STANDARD_ANALYSIS = (
    concrete_standard_analysis_generator_assume_already_has_rsid(
        base_name="said_et_al_2022_crp_eur",
        raw_gwas_data_task=SAID_CRP_EUR_DATA_RAW,
        fmt=GWASLabColumnSpecifiers(
            rsid="hm_rsid",
            chrom="hm_chrom",
            pos="hm_pos",
            nea="hm_other_allele",
            ea="hm_effect_allele",
            beta="hm_beta",
            se="standard_error",
            p="p_value",
        ),
        sample_size=SAID_ET_AL_EUR_CRP_SAMPLE_SIZE,
        phenotype_info_for_ldsc=QuantPhenotype(),
    )
)
