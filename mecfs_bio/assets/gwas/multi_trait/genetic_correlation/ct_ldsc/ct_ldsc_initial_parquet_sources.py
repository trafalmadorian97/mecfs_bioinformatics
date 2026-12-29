"""Parquet inputs for cross-trait LD score regression."""

from mecfs_bio.assets.gwas.asthma.han_et_al_2022.analysis.asthma_standard_analysis import (
    HAN_ASTHMA_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.asthma.han_et_al_2022.auxiliary.prevalence_info import (
    HAN_ET_AL_ASTHMA_PREVALENCE_INFO,
)
from mecfs_bio.assets.gwas.blood_pressure.keaton_et_al_diastolic.analysis.keaton_dbp_standard_analysis import (
    KEATON_DBP_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.bmi.pulit_et_al_2018.analysis.pulit_bmi_standard_analysis import (
    PULIT_ET_AL_2018_BMI_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.c_reactive_protein.said_et_al.analysis.said_crp_standard_analysis import (
    SAID_ET_AL_EUR_CRP_SAMPLE_SIZE,
    SAID_ET_AL_EUR_CRP_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.ebv_dna.nyeo_et_al.analysis.ebv_dna_standard_analysis import (
    EBV_DNA_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.educational_attainment.lee_et_al_2018.processed_gwas_data.lee_et_al_magma_task_generator import (
    LEE_ET_AL_2018_COMBINED_MAGMA_TASKS,
)
from mecfs_bio.assets.gwas.eosinophil_count.vuckovic_et_al_2020.analysis.vuckovic_eosinophil_count_standard_analysis import (
    VUCKOVIC_EOSINOPHIL_COUNT_SAMPLE_SIZE,
    VUCKOVIC_EOSINOPHIL_COUNT_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.fibromyalgia.Kerrebijn_et_al.analysis.standard_analysis_kerrebijin_fibro import (
    KERREBIJN_ET_AL_FIBRO_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.heart_rate_recovery.verweij_et_al_2018.analysis.verweiji_standard_analysis import (
    VERWEIJI_ET_AL_HRR_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.inflammatory_bowel_disease.liu_et_al_2023.auxiliary.prevalence_nfo import (
    LIU_ET_AL_IBD_PREVALENCE_INFO,
)
from mecfs_bio.assets.gwas.inflammatory_bowel_disease.liu_et_al_2023.processed_gwas_data.liu_et_al_2023_eur_37_harmonized_assign_rsid_via_snp150_annovar import (
    LIU_ET_AL_2023_ASSIGN_RSID_VIA_SNP150_ANNOVAR,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.auxiliary.prevalance_info import (
    DECODE_ME_PREVALENCE_INFO,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.processed_gwas_data.decode_me_annovar_37_rsids_assignment import (
    DECODE_ME_GWAS_1_37_ANNOVAR_DBSNP150_RSID_ASSIGNED_KEEP_AMBIGUOUS,
)
from mecfs_bio.assets.gwas.migraine.uk_biobank_2025.analysis.uk_biobank_2025_migraine_standard_analysis import (
    UK_BIOBANK_2025_EUR_MIGRAINE_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.multisite_pain.johnston_et_al.analysis.johnston_standard_analysis import (
    JOHNSTON_ET_AL_PAIN_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.rheumtoid_arthritis.decode_seropositive.analysis.ra_seropositive_standard_analysis import (
    SEROPOSITIVE_RA_PREVALENCE_INFO,
    SEROPOSITIVE_RA_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.schizophrenia.pgc2022.auxiliary.prevalance_info import (
    PGC_2022_PREVALENCE_INFO,
)
from mecfs_bio.assets.gwas.schizophrenia.pgc2022.processed.standard_analysis_sc_pgc_2022 import (
    SCH_PGC_2022_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.sleep.portas_et_al_2026.analysis.portas_sleep_standard_analysis import (
    PORTAS_SAMPLE_SIZE,
    PORTAS_SLEEP_DURATION_STANDARD_ANALYSIS,
    PORTAS_SLEEP_EFFICIENCY_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.syncope.aegisdottir_et_al.auxiliary.prevelnce_info import (
    AEGISDOTTIR_SYNCOPE_PREVALENCE_INFO,
)
from mecfs_bio.assets.gwas.syncope.aegisdottir_et_al.processed.syncope_sumstats_liftover_hapmap3_dedup_parquet import (
    AEGISDOTTIR_SYNCOPE_LIFTOVER_HAPMAP3_DEDUP_PARQUET,
)
from mecfs_bio.assets.gwas.systemic_lupus_erythematosus.bentham_et_al_2015.analysis_results.bentham_2015_standard_analysis import (
    BENTHAM_LUPUS_STANDARD_ANALYSIS,
)
from mecfs_bio.assets.gwas.systemic_lupus_erythematosus.bentham_et_al_2015.auxiliary.prevalence_info import (
    BENTHAM_LUPUS_PREVALENCE_INFO,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_genetic_corr_by_ct_ldsc_task import (
    BinaryPhenotypeSampleInfo,
    QuantPhenotype,
    SumstatsSource,
)
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.compute_beta_pipe import (
    ComputeBetaIfNeededPipe,
    ComputeBetaPipe,
)
from mecfs_bio.build_system.task.pipes.compute_se_pipe import ComputeSEPipe
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.set_col_pipe import SetColToConstantPipe
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_RSID_COL,
    GWASLAB_SAMPLE_SIZE_COLUMN,
)

CT_LDSC_INITIAL_PARQUET_SOURCES: list[SumstatsSource] = [
    SumstatsSource(
        DECODE_ME_GWAS_1_37_ANNOVAR_DBSNP150_RSID_ASSIGNED_KEEP_AMBIGUOUS.join_task,
        alias="DecodeME",
        pipe=CompositePipe(
            [
                RenameColPipe(old_name="rsid", new_name=GWASLAB_RSID_COL),
                # Total sample size from the preprint.
                SetColToConstantPipe(GWASLAB_SAMPLE_SIZE_COLUMN, constant=275_488),
            ]
        ),
        sample_info=DECODE_ME_PREVALENCE_INFO,
    ),
    SumstatsSource(
        VERWEIJI_ET_AL_HRR_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="HR_recovery",
        pipe=SetColToConstantPipe(
            GWASLAB_SAMPLE_SIZE_COLUMN,
            58_818,  # from abstract
        ),
        sample_info=QuantPhenotype(),
    ),
    SumstatsSource(
        JOHNSTON_ET_AL_PAIN_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Multisite_pain",
        pipe=SetColToConstantPipe(
            GWASLAB_SAMPLE_SIZE_COLUMN, constant=387_649
        ),  # GWAS Catalog
        sample_info=QuantPhenotype(),
    ),
    SumstatsSource(
        SCH_PGC_2022_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Schizophrenia",
        pipe=SetColToConstantPipe(
            GWASLAB_SAMPLE_SIZE_COLUMN,
            constant=130_644,  # from summary statistics file (130644=53386+77258)
        ),
        sample_info=PGC_2022_PREVALENCE_INFO,
    ),
    # https://www.nature.com/articles/s41467-020-15649-3#Sec28
    SumstatsSource(
        HAN_ASTHMA_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Asthma",
        pipe=CompositePipe(
            [
                SetColToConstantPipe(
                    GWASLAB_SAMPLE_SIZE_COLUMN,
                    constant=393_859,  # from summary statistics file
                ),
                ComputeBetaPipe(),
                ComputeSEPipe(),
            ]
        ),
        sample_info=HAN_ET_AL_ASTHMA_PREVALENCE_INFO,
    ),
    SumstatsSource(
        KEATON_DBP_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="DBP",
        pipe=SetColToConstantPipe(
            GWASLAB_SAMPLE_SIZE_COLUMN,
            729_882,  # from summary statistics file
        ),
        sample_info=QuantPhenotype(),
    ),
    SumstatsSource(
        LEE_ET_AL_2018_COMBINED_MAGMA_TASKS.parquet_file_task,
        alias="Educational_attainment",
        pipe=SetColToConstantPipe(
            GWASLAB_SAMPLE_SIZE_COLUMN,
            257_841,  # GWASLAB metadata
        ),
        sample_info=QuantPhenotype(),
    ),
    SumstatsSource(
        LIU_ET_AL_2023_ASSIGN_RSID_VIA_SNP150_ANNOVAR,
        alias="Inflammatory_bowel_disease",
        pipe=CompositePipe(
            [
                RenameColPipe(old_name="rsid", new_name=GWASLAB_RSID_COL),
                # 25,042 cases and 34,915 controls.
                SetColToConstantPipe(GWASLAB_SAMPLE_SIZE_COLUMN, constant=59_957),
            ]
        ),
        sample_info=LIU_ET_AL_IBD_PREVALENCE_INFO,
    ),
    SumstatsSource(
        AEGISDOTTIR_SYNCOPE_LIFTOVER_HAPMAP3_DEDUP_PARQUET,
        alias="Syncope",
        pipe=CompositePipe(
            [
                SetColToConstantPipe(
                    GWASLAB_SAMPLE_SIZE_COLUMN,
                    946_861,
                ),
                ComputeBetaIfNeededPipe(),
            ]
        ),
        sample_info=AEGISDOTTIR_SYNCOPE_PREVALENCE_INFO,
    ),
    SumstatsSource(
        BENTHAM_LUPUS_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Lupus",
        pipe=SetColToConstantPipe(GWASLAB_SAMPLE_SIZE_COLUMN, 14_267),
        sample_info=BENTHAM_LUPUS_PREVALENCE_INFO,
    ),
    SumstatsSource(
        EBV_DNA_STANDARD_ANALYSIS.tasks.magma_tasks.parquet_file_task,
        alias="EBV_DNA",
        sample_info=QuantPhenotype(),
        pipe=SetColToConstantPipe(GWASLAB_SAMPLE_SIZE_COLUMN, 490_560),
    ),
    SumstatsSource(
        UK_BIOBANK_2025_EUR_MIGRAINE_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Migraine",
        sample_info=BinaryPhenotypeSampleInfo(
            sample_prevalence=25393 / 458440,  # GWAS Catalog
            estimated_population_prevalence=0.104,  # UK prevalence from https://pmc.ncbi.nlm.nih.gov/articles/PMC11753071/
            total_sample_size=458440,  # The UK Biobank migraine data lack per-SNP sample sizes.
        ),
    ),
    SumstatsSource(
        KERREBIJN_ET_AL_FIBRO_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Fibromyalgia",
        sample_info=BinaryPhenotypeSampleInfo(
            sample_prevalence=0.5,
            estimated_population_prevalence=0.027,  # https://www.nature.com/articles/s41467-026-75256-6
        ),
    ),
    SumstatsSource(
        SEROPOSITIVE_RA_STANDARD_ANALYSIS.tasks.magma_tasks.parquet_file_task,
        alias="Seropositive_RA",
        sample_info=SEROPOSITIVE_RA_PREVALENCE_INFO,
    ),
    SumstatsSource(
        SAID_ET_AL_EUR_CRP_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="CRP",
        sample_info=QuantPhenotype(total_sample_size=SAID_ET_AL_EUR_CRP_SAMPLE_SIZE),
    ),
    SumstatsSource(
        PULIT_ET_AL_2018_BMI_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="BMI",
        sample_info=QuantPhenotype(),
    ),
    SumstatsSource(
        PORTAS_SLEEP_DURATION_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Sleep_duration",
        sample_info=QuantPhenotype(total_sample_size=PORTAS_SAMPLE_SIZE),
    ),
    SumstatsSource(
        PORTAS_SLEEP_EFFICIENCY_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Sleep_efficiency",
        sample_info=QuantPhenotype(total_sample_size=PORTAS_SAMPLE_SIZE),
    ),
    SumstatsSource(
        VUCKOVIC_EOSINOPHIL_COUNT_STANDARD_ANALYSIS.magma_tasks.parquet_file_task,
        alias="Eosinophil_count",
        sample_info=QuantPhenotype(
            total_sample_size=VUCKOVIC_EOSINOPHIL_COUNT_SAMPLE_SIZE
        ),
    ),
]
