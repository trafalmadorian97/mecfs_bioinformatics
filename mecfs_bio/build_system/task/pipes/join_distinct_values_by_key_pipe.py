"""
Collapse a table to one row per key, joining the distinct values of one column.
"""

import narwhals
import polars as pl
from attrs import frozen

from mecfs_bio.build_system.task.pipes.data_processing_pipe import DataProcessingPipe


@frozen(slots=True)
class JoinDistinctValuesByKeyPipe(DataProcessingPipe):
    """
    Keeps only key_col and value_col, one row per key. The distinct non-null values of value_col
    are sorted and joined by separator; a key with no non-null value gets null. Useful before a
    join on key_col that must not duplicate the rows of the other table.
    """

    key_col: str
    value_col: str
    separator: str

    def __attrs_post_init__(self) -> None:
        assert self.key_col != self.value_col, (
            f"key and value columns must differ, got {self.key_col} twice"
        )

    def process(self, x: narwhals.LazyFrame) -> narwhals.LazyFrame:
        values = pl.col(self.value_col).drop_nulls().unique().sort()
        collapsed = (
            x.collect()
            .to_polars()
            .group_by(self.key_col)
            .agg(
                pl.when(values.len() > 0)
                .then(values.str.join(self.separator))
                .otherwise(None)
                .alias(self.value_col)
            )
        )
        return narwhals.from_native(collapsed).lazy()
