from typing import Literal

import structlog
import xarray as xr
from attrs import frozen
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist

from mecfs_bio.build_system.task.xr_pipes.xr_data_pipe import (
    XRDataPipe,
)

Linkage = Literal["average"]
Metric = Literal["correlation", "euclidean"]
logger = structlog.get_logger()


@frozen(slots=True)
class XRCluster(XRDataPipe):
    """
    Cluster a DataArray along a given dimension. With optimal_ordering enabled,
    SciPy rotates branches of the same tree to minimize the sum of distances
    between adjacent leaves.
    """

    array_name: str
    dim: str
    metric: Metric = "correlation"
    method: Linkage = "average"
    optimal_ordering: bool = False

    def process(self, ds: xr.Dataset) -> xr.Dataset:
        array = ds[self.array_name]
        if array.sizes[self.dim] <= 1:
            return ds
        array = array.transpose(self.dim, ...)
        X = array.values

        logger.debug(f"Clustering X with X.shape={X.shape}")
        row_dist = pdist(X, metric=self.metric)
        row_linkage = linkage(
            row_dist, method=self.method, optimal_ordering=self.optimal_ordering
        )
        row_order = leaves_list(row_linkage)
        ds = ds.isel(
            {
                self.dim: row_order,
            }
        )
        return ds
