from pathlib import Path

import pytest

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.directory_asset import DirectoryAsset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.simple_directory_meta import SimpleDirectoryMeta
from mecfs_bio.build_system.meta.simple_file_meta import SimpleFileMeta
from mecfs_bio.build_system.task.external_file_copy_task import ExternalFileCopyTask
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.magma.magma_gene_set_analysis_task import (
    MagmaGeneSetAnalysisTask,
    ModelParams,
    SetOrCovar,
)
from mecfs_bio.build_system.wf.base_wf import make_wf

_dummy_spec_data_1 = """GENE
1
10
100"""


_dummy_spec_data_2 = """GENE  Cluster132
1   0.002768
10  0.004922
100 0.002771 """


@pytest.mark.parametrize(
    "dummy_spec_data,model_params",
    [
        [_dummy_spec_data_1, None],
        [
            _dummy_spec_data_2,
            ModelParams(direction_covar="greater", condition_hide=[], joint_pairs=True),
        ],
    ],
)
def test_gene_set_analysis_empty_gene_sets(
    tmp_path: Path, dummy_spec_data: str, model_params: ModelParams | None
) -> None:
    """
    Verify that we can gracefully handle the case in which we are asked to perform joint gene-set analysis without any gene sets
    This situation arises in MAGMA when no gene sets are significant
    """
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    dummy_spec_matrix_path = tmp_path / "dummy_spec_matrix.txt"
    dummy_spec_matrix_path.write_text(dummy_spec_data)
    gene_set_covar_analysis_task = MagmaGeneSetAnalysisTask(
        meta=SimpleDirectoryMeta("GeneSetAnalysis"),
        magma_binary_task=FakeTask(meta=SimpleFileMeta("MagmaBinary")),
        magma_gene_analysis_task=FakeTask(meta=SimpleFileMeta("MagmaGeneAnalysis")),
        gene_set_or_covar_task=ExternalFileCopyTask(
            SimpleFileMeta("gene_sets_task"), external_path=dummy_spec_matrix_path
        ),
        set_or_covar="covar",
        model_params=model_params,
    )

    def fetch(asset_id: AssetId) -> Asset:
        if asset_id == "gene_sets_task":
            return FileAsset(dummy_spec_matrix_path)
        else:
            raise ValueError(
                f"Test failure!  Task tried to access asset: {asset_id}.  It should have terminated before this point"
            )

    result = gene_set_covar_analysis_task.execute(
        scratch_dir=scratch, fetch=fetch, wf=make_wf()
    )
    assert isinstance(result, DirectoryAsset)


class _ReachedMagma(Exception):
    """
    Raised by the fake fetch below when the task asks for the MAGMA binary. The task only does
    so once it has decided that the file has enough gene sets to run MAGMA.
    """


# A file for --gene-covar: a table with a GENE column, then one column per gene set.
_covar_data_one_set = """GENE  SetA
1   1
10  0"""

# A file for --set-annot: one gene set per line. The third line is longer than the first two,
# so the file cannot be read as a table.
_set_data_three_sets = """SetA 1 10
SetB 1
SetC 1 10 100 1000
"""

_set_data_one_set = "SetA 1 10\n"

_JOINT_PAIRS = ModelParams(direction_covar=None, condition_hide=[], joint_pairs=True)


@pytest.mark.parametrize(
    "gene_set_data,set_or_covar,model_params,expect_magma_to_run",
    [
        [_covar_data_one_set, "covar", None, True],
        [_set_data_three_sets, "set", None, True],
        # A joint pairs model needs two gene sets.
        [_set_data_one_set, "set", _JOINT_PAIRS, False],
        ["", "set", None, False],
    ],
)
def test_gene_set_analysis_counts_gene_sets_in_both_file_formats(
    tmp_path: Path,
    gene_set_data: str,
    set_or_covar: SetOrCovar,
    model_params: ModelParams | None,
    expect_magma_to_run: bool,
) -> None:
    """
    Verify that MAGMA is run when the file has enough gene sets and skipped when it does not,
    for a table of gene sets (--gene-covar) and for one gene set per line (--set-annot).
    """
    gene_set_path = tmp_path / "gene_sets.txt"
    gene_set_path.write_text(gene_set_data)
    task = MagmaGeneSetAnalysisTask(
        meta=SimpleDirectoryMeta("GeneSetAnalysis"),
        magma_binary_task=FakeTask(meta=SimpleFileMeta("MagmaBinary")),
        magma_gene_analysis_task=FakeTask(meta=SimpleFileMeta("MagmaGeneAnalysis")),
        gene_set_or_covar_task=ExternalFileCopyTask(
            SimpleFileMeta("gene_sets_task"), external_path=gene_set_path
        ),
        set_or_covar=set_or_covar,
        model_params=model_params,
    )

    def fetch(asset_id: AssetId) -> Asset:
        if asset_id == "gene_sets_task":
            return FileAsset(gene_set_path)
        if asset_id == "MagmaBinary":
            raise _ReachedMagma()
        raise ValueError(f"Test failure! Task tried to access asset: {asset_id}")

    if expect_magma_to_run:
        with pytest.raises(_ReachedMagma):
            task.execute(scratch_dir=tmp_path, fetch=fetch, wf=make_wf())
    else:
        result = task.execute(scratch_dir=tmp_path, fetch=fetch, wf=make_wf())
        assert isinstance(result, DirectoryAsset)
