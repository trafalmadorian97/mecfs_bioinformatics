"""
The UKB-PPP Olink (HapMap3, European discovery cohort) and deCODE SomaScan SMP (HapMap3)
databases as ProteinStudy objects for cross-study comparison.
"""

from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_database_protein_files import (
    HAPMAP_3_DECODE_SMP_DATABASE,
)
from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_index import (
    HAPMAP_3_DECODE_SMP_INDEX,
)
from mecfs_bio.assets.gwas.ukbb_ppp.ppp_database.hapmap3.eur_discovery_hapmap3_ppp_database_protein_files import (
    HAPMAP_3_PPP_DATABASE,
)
from mecfs_bio.assets.gwas.ukbb_ppp.ppp_database.hapmap3.eur_discovery_hapmap3_ppp_heritability import (
    PPP_SAMPLE_SIZES,
)
from mecfs_bio.assets.gwas.ukbb_ppp.ppp_database.hapmap3.hapmap_3_ppp_index import (
    HAPMAP_3_PPP_DATABASE_INDEX,
)
from mecfs_bio.assets.reference_data.magma_gene_locations.processed.magma_entrez_gene_locations_data_build_38_unzipped import (
    MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_38_EXTRACTED,
)
from mecfs_bio.assets.reference_data.pqtls.processed.sun_et_al_2023_st3_extracted import (
    SUN_ET_AL_2023_ST3_EXTRACTED,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.decode_protein_study import (
    DecodeProteinStudy,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.ppp_protein_study import (
    PppProteinStudy,
)

PPP_STUDY = PppProteinStudy(
    protein_tasks=HAPMAP_3_PPP_DATABASE.protein_tasks,
    index_task=HAPMAP_3_PPP_DATABASE_INDEX,
    sample_size_task=PPP_SAMPLE_SIZES,
    gene_coords_task=SUN_ET_AL_2023_ST3_EXTRACTED,
)

DECODE_STUDY = DecodeProteinStudy(
    protein_tasks=HAPMAP_3_DECODE_SMP_DATABASE.protein_tasks,
    index_task=HAPMAP_3_DECODE_SMP_INDEX,
    gene_coords_task=MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_38_EXTRACTED,
)
