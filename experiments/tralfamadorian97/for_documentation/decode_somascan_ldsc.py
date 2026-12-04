from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_smp_heritability import \
    HAPMAP_3_DECODE_SMP_HERITABILITY_FIGURE_TABLE
from mecfs_bio.figures.key_scripts.regenerate_figures import regenerate_figures


def go():
    DEFAULT_RUNNER.run(
        [
            HAPMAP_3_DECODE_SMP_HERITABILITY_FIGURE_TABLE
        ],
        must_rebuild_transitive=[
            HAPMAP_3_DECODE_SMP_HERITABILITY_FIGURE_TABLE
        ]
    )
    regenerate_figures(
        [HAPMAP_3_DECODE_SMP_HERITABILITY_FIGURE_TABLE]
    )


if __name__ == '__main__':
    go()