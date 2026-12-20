"""Syncope summary statistics after HapMap3 restriction and variant deduplication."""

from mecfs_bio.assets.gwas.syncope.aegisdottir_et_al.processed.syncope_sumstats_liftover_hapmap3_dedup import (
    AEGISDOTTIR_SYNCOPE_LIFTOVER_SUMSTATS_HAPMAP3_DEDUP,
)
from mecfs_bio.build_system.task.gwaslab.gwaslab_sumstats_to_table_task import (
    GwasLabSumstatsToTableTask,
)

AEGISDOTTIR_SYNCOPE_LIFTOVER_HAPMAP3_DEDUP_PARQUET = (
    GwasLabSumstatsToTableTask.create_from_source_task(
        source_tsk=AEGISDOTTIR_SYNCOPE_LIFTOVER_SUMSTATS_HAPMAP3_DEDUP,
        asset_id="aegisdottir_syncope_liftover_hapmap3_dedup_parquet",
        sub_dir="processed",
    )
)
