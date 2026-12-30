"""
Davies et al. (2018) UK Biobank reaction time, GCST006268.

Preserve the reported effect direction. The authors supply signed betas and
two-sided p-values, so the LD score analyses infer standard errors from them.
"""

from mecfs_bio.asset_generator.concrete_standard_analysis_task_generator import (
    concrete_standard_analysis_generator_assume_already_has_rsid,
)
from mecfs_bio.assets.gwas.reaction_time.davies_et_al_2018.raw.davies_reaction_time_raw import (
    DAVIES_REACTION_TIME_RAW,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_create_sumstats_task import (
    GWASLabColumnSpecifiers,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_genetic_corr_by_ct_ldsc_task import (
    QuantPhenotype,
)
from mecfs_bio.build_system.task.pipes.compute_se_pipe import ComputeSEPipe

# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006268/harmonised/29844566-GCST006268-EFO_0008393.h.tsv.gz-meta.yaml
DAVIES_REACTION_TIME_SAMPLE_SIZE = 330_069

DAVIES_REACTION_TIME_STANDARD_ANALYSIS = (
    concrete_standard_analysis_generator_assume_already_has_rsid(
        base_name="davies_et_al_2018_reaction_time",
        raw_gwas_data_task=DAVIES_REACTION_TIME_RAW,
        fmt=GWASLabColumnSpecifiers(
            chrom="CHR",
            pos="BP",
            rsid="MarkerName",
            ea="Effect_allele",
            nea="Other_allele",
            beta="Beta",
            p="P",
        ),
        sample_size=DAVIES_REACTION_TIME_SAMPLE_SIZE,
        phenotype_info_for_ldsc=QuantPhenotype(),
        pre_sldsc_pipe=ComputeSEPipe(),
    )
)
