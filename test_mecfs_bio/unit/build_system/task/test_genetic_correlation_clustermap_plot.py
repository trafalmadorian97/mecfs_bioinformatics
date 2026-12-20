from pathlib import Path

import pandas as pd
import xarray as xr

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.meta.simple_file_meta import SimpleFileMeta
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.genetic_correlation_clustermap_task import (
    XR_GENETIC_CORR_ARRAY,
    XR_TRAIT_1_DIM,
    XR_TRAIT_2_DIM,
    GeneticCorrelationClustermapTask,
    GeneticCorrSource,
    RGWithAsterisk,
)
from mecfs_bio.build_system.task.xr_pipes.xr_identity import (
    XRIdentityPipe,
)
from mecfs_bio.build_system.wf.base_wf import make_wf


def test_optimal_ordering_is_default_on_both_axes_and_can_be_disabled() -> None:
    # A and B cluster first. C is closer to B, so B belongs in the middle.
    dims = (XR_TRAIT_1_DIM, XR_TRAIT_2_DIM)
    profiles = xr.Dataset(
        {
            XR_GENETIC_CORR_ARRAY: (
                dims,
                [[1.0, 0.9, 0.1], [0.9, 1.0, 0.3], [0.1, 0.3, 1.0]],
            )
        },
        coords={dim: ["A", "B", "C"] for dim in dims},
    )
    source = GeneticCorrSource(
        task=FakeTask(
            ResultTableMeta(
                id="pairs", trait="multi_trait", project="test", extension=".parquet"
            )
        )
    )
    default = GeneticCorrelationClustermapTask.create_std_with_clustering(
        "default", genetic_corr_source=source, plot_options=RGWithAsterisk()
    )
    unoptimized = GeneticCorrelationClustermapTask.create_std_with_clustering(
        "unoptimized",
        genetic_corr_source=source,
        plot_options=RGWithAsterisk(),
        optimal_ordering=False,
    )
    default_result = default.xr_pipe.process(profiles)
    unoptimized_result = unoptimized.xr_pipe.process(profiles)
    for dim in dims:
        assert default_result[dim].values[1] == "B"
        assert unoptimized_result[dim].values[1] == "A"


def test_genetic_correlation_clustermap(tmp_path: Path) -> None:
    df_loc = tmp_path / "df.csv"
    df = pd.DataFrame(
        {
            "p1": ["multisite_pain", "multisite_pain", "schizophrenia"],
            "p2": ["schizophrenia", "asthma", "asthma"],
            "rg": [0.0780454039363654, 0.2669804689854996, 0.0582518935695738],
            "p": [0.0005428096193185, 2.0149832056929464e-25, 0.0107988881808604],
        }
    )
    df.to_csv(df_loc, index=False)
    scratch_loc = tmp_path / "scratch"
    scratch_loc.mkdir(exist_ok=True, parents=True)
    task = GeneticCorrelationClustermapTask(
        meta=SimpleFileMeta(AssetId("plot")),
        genetic_corr_source=GeneticCorrSource(
            task=FakeTask(
                SimpleFileMeta(
                    AssetId(
                        "corr_df",
                    ),
                    read_spec=DataFrameReadSpec(DataFrameTextFormat(",")),
                )
            )
        ),
        plot_options=RGWithAsterisk(),
        xr_pipe=XRIdentityPipe(),
    )

    def fetch(asset_id: AssetId) -> Asset:
        if asset_id == "corr_df":
            return FileAsset(df_loc)
        raise NotImplementedError()

    result = task.execute(scratch_dir=scratch_loc, fetch=fetch, wf=make_wf())
    assert isinstance(result, FileAsset)
