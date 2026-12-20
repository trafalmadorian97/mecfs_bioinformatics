from mecfs_bio.assets.gwas.multi_trait.genetic_correlation.ct_ldsc.ct_ldsc_fast_initial_asset_generator import (
    CT_LDSC_FAST_INITIAL_ASSET_GENERATOR,
)
from mecfs_bio.build_system.task.genetic_correlation_clustermap_task import (
    GeneticCorrelationClustermapTask,
    GeneticCorrSource,
    RGWithAsterisk,
)

CT_LDSC_FAST_INITIAL_PLOT = GeneticCorrelationClustermapTask.create_std_with_clustering(
    "initial_genetic_correlation_by_fast_ct_ldsc_plot",
    genetic_corr_source=GeneticCorrSource(
        task=CT_LDSC_FAST_INITIAL_ASSET_GENERATOR.pairs_task
    ),
    plot_options=RGWithAsterisk(color_scale="tropic"),
    optimal_ordering=True,
)
