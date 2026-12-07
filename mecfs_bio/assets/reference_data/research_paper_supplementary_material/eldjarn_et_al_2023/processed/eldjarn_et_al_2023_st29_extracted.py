"""
Extract sheet ST29_protein_classification from the Eldjarn et al. 2023 supplementary tables:
one row per protein targeted by Olink or SomaScan, pairing each Olink assay (OlinkID) with the
SomaScan assays (SeqId) of the same protein, with the Olink-SomaScan correlation in the deCODE
samples ("olink smp corr") and the paper's confidence tier. The header is on row 3.

Only the columns the PPP-deCODE pairing uses are kept.
"""

from mecfs_bio.assets.reference_data.research_paper_supplementary_material.eldjarn_et_al_2023.raw.eldjarn_et_al_2023_supplementary_raw import (
    ELDJARN_ET_AL_2023_SUPPLEMENTARY_RAW,
)
from mecfs_bio.build_system.task.dataframe_output import ParquetOutFormat
from mecfs_bio.build_system.task.extract_sheet_from_excel_file_task import (
    ExtractSheetFromExelFileTask,
)
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe

ST29_UNIPROT_COL = "UniProt"
ST29_OLINK_ID_COL = "OlinkID"
ST29_SEQ_ID_COL = "SeqId"
ST29_TARGETED_SOMA_COL = "Targeted Soma"
ST29_OLINK_SMP_CORR_COL = "olink smp corr"
ST29_CONFIDENCE_TIER_COL = "confidence tier"
ST29_CIS_PQTL_BOTH_HIGH_CORR_COL = "cis pQTL on both and high correlation (> 0.5)"
# Y or N: whether the platform's assay has a cis pQTL (Olink: UKB British-Irish; SomaScan: deCODE).
ST29_CIS_PQTL_OLINK_COL = "cis pQTL olink"
ST29_CIS_PQTL_SOMA_COL = "cis pQTL soma"

ELDJARN_ET_AL_2023_ST29_EXTRACTED = ExtractSheetFromExelFileTask.create(
    asset_id="eldjarn_et_al_2023_st29_extracted",
    source_excel_file_task=ELDJARN_ET_AL_2023_SUPPLEMENTARY_RAW,
    sheet_name="ST29_protein_classification",
    out_format=ParquetOutFormat(),
    skiprows=2,
    post_pipe=SelectColPipe(
        cols_to_select=[
            ST29_UNIPROT_COL,
            ST29_OLINK_ID_COL,
            ST29_SEQ_ID_COL,
            ST29_TARGETED_SOMA_COL,
            ST29_OLINK_SMP_CORR_COL,
            ST29_CONFIDENCE_TIER_COL,
            ST29_CIS_PQTL_BOTH_HIGH_CORR_COL,
            ST29_CIS_PQTL_OLINK_COL,
            ST29_CIS_PQTL_SOMA_COL,
        ]
    ),
)
