from mecfs_bio.assets.diagrams.bf_vs_pvalue import BF_VS_PVALUE_DIAGRAM
from mecfs_bio.assets.diagrams.liability_threshold_model import LIABILITY_THRESHOLD_MODEL_DIAGRAM
from mecfs_bio.figures.key_scripts.push_figures import push_figures
from mecfs_bio.figures.key_scripts.regenerate_figures import regenerate_figures
from mecfs_bio.assets.diagrams.liftover_chain_blocks import LIFTOVER_CHAIN_BLOCKS_DIAGRAM

def go():
    regenerate_figures([
        # LIABILITY_THRESHOLD_MODEL_DIAGRAM
        LIFTOVER_CHAIN_BLOCKS_DIAGRAM
    #     BF_VS_PVALUE_DIAGRAM
    ])

    push_figures()

if __name__ == '__main__':
    go()