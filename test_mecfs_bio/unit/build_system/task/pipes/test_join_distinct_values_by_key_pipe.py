import narwhals
import polars as pl

from mecfs_bio.build_system.task.pipes.join_distinct_values_by_key_pipe import (
    JoinDistinctValuesByKeyPipe,
)


def test_one_row_per_key_with_sorted_distinct_values_joined() -> None:
    frame = pl.DataFrame(
        {
            "accession": ["P1", "P2", "P2", "P2", "P3"],
            "symbol": ["A", "DEFA1B", "DEFA1", "DEFA1", None],
            "other": [1, 2, 3, 4, 5],
        }
    )
    result = (
        JoinDistinctValuesByKeyPipe(
            key_col="accession", value_col="symbol", separator=" | "
        )
        .process(narwhals.from_native(frame).lazy())
        .collect()
        .to_polars()
        .sort("accession")
    )
    assert result.to_dict(as_series=False) == {
        "accession": ["P1", "P2", "P3"],
        "symbol": ["A", "DEFA1 | DEFA1B", None],
    }
