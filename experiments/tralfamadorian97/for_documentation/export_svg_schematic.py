from mecfs_bio.assets.diagrams.coloc_configuration_grid import COLOC_CONFIGURATION_GRID_DIAGRAM
from mecfs_bio.assets.diagrams.ld_same_branch_correlation import LD_SAME_BRANCH_CORRELATION_DIAGRAM
from mecfs_bio.assets.diagrams.liftover_chain_blocks import LIFTOVER_CHAIN_BLOCKS_DIAGRAM
from mecfs_bio.assets.diagrams.liftover_orientation_error import LIFTOVER_ORIENTATION_ERROR_DIAGRAM
from mecfs_bio.figures.key_scripts.push_figures import push_figures
from mecfs_bio.figures.key_scripts.regenerate_figures import regenerate_figures


def go():
    regenerate_figures([
        # LIFTOVER_CHAIN_BLOCKS_DIAGRAM
        LIFTOVER_ORIENTATION_ERROR_DIAGRAM
    ])
    # push_figures()

if __name__ == '__main__':
    go()