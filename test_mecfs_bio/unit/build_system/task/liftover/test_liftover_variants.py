import polars as pl
import pytest

from mecfs_bio.build_system.task.liftover.liftover_variants import (
    LiftoverColumns,
    LiftoverOptions,
    lift_with_status,
    liftover_variants,
    mark_destination_collisions,
)
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_BETA_COL,
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
)
from mecfs_bio.constants.liftover_constants import (
    LIFTOVER_REVERSE_COL,
    LIFTOVER_SRC_CHROM_COL,
    LIFTOVER_SRC_POS_COL,
    LIFTOVER_STATUS_COL,
)
from test_mecfs_bio.unit.build_system.task.liftover.liftover_fixtures import (
    Row,
    frame,
    indel,
    lift,
    mnp,
    snv,
    statuses,
    toy_segments,
)


def _destination(out: pl.DataFrame) -> tuple[int, str, str]:
    return (
        out[GWASLAB_POS_COL][0],
        out[GWASLAB_EFFECT_ALLELE_COL][0],
        out[GWASLAB_NON_EFFECT_ALLELE_COL][0],
    )


def test_forward_block_first_and_last_base() -> None:
    out = lift([snv(1, 101), snv(1, 150)])  # src0 100 and 149
    assert out[GWASLAB_POS_COL].to_list() == [501, 550]
    assert out[GWASLAB_CHROM_COL].to_list() == [1, 1]


def test_reverse_snv_position_and_complement() -> None:
    out = lift([snv(1, 301, ea="A", nea="G")])  # src0 300 -> 750 + (349 - 300) = 799
    assert _destination(out) == (800, "T", "C")
    assert out[LIFTOVER_REVERSE_COL].to_list() == [True]


def test_reverse_mnp_takes_last_base_position() -> None:
    out = lift([mnp(1, 301, ea="AC", nea="GT")])  # end0 301 -> 798 -> pos 799
    assert _destination(out) == (799, "GT", "AC")


def test_statuses() -> None:
    rows = [
        snv(1, 155),
        indel(1, 148, nea="A", ea="AGGGG"),
        snv(1, 401),
        snv(1, 451),
        indel(1, 305, nea="A", ea="AT"),
        snv(24, 1000),
        snv(1, 101),
    ]
    assert statuses(lift(rows, keep_failed=True)) == [
        "unmapped",
        "span_broken",
        "cross_chrom",
        "cross_chrom",
        "reverse_strand_indel",
        "unsupported_chrom",
        "mapped",
    ]


def test_failed_rows_have_null_destination_and_keep_source() -> None:
    out = lift([snv(1, 155)], keep_failed=True)
    row = out.row(0, named=True)
    assert row[GWASLAB_CHROM_COL] is None
    assert row[GWASLAB_POS_COL] is None
    assert (row[LIFTOVER_SRC_CHROM_COL], row[LIFTOVER_SRC_POS_COL]) == (1, 155)


def test_allow_cross_chrom_maps_to_primary_but_not_alt() -> None:
    out = lift([snv(1, 401), snv(1, 451)], keep_failed=True, allow_cross_chrom=True)
    assert statuses(out) == ["mapped", "cross_chrom"]
    assert out.row(0, named=True)[GWASLAB_CHROM_COL] == 2
    assert out.row(0, named=True)[GWASLAB_POS_COL] == 11


def test_default_drops_failed_rows_keeps_columns_and_order() -> None:
    rows = [
        Row(chrom=1, pos=220, ea="A", nea="G", beta=0.1),
        snv(1, 155),
        Row(chrom=1, pos=101, ea="A", nea="G", beta=0.2),
        Row(chrom=1, pos=180, ea="A", nea="G", beta=0.3),
        Row(chrom=1, pos=130, ea="A", nea="G", beta=0.4),
    ]
    out = lift(rows)
    assert LIFTOVER_STATUS_COL not in out.columns
    assert out[GWASLAB_POS_COL].to_list() == [630, 501, 590, 530]
    assert out[GWASLAB_BETA_COL].to_list() == [0.1, 0.2, 0.3, 0.4]


def test_relifting_a_lifted_table_fails() -> None:
    once = lift([snv(1, 101)])
    with pytest.raises(AssertionError):
        liftover_variants(once, toy_segments(), LiftoverColumns(), LiftoverOptions())


def test_uncomplementable_allele_on_reverse_block_fails() -> None:
    with pytest.raises(AssertionError):
        lift([snv(1, 301, ea="N", nea="G")])


def test_lowercase_reverse_alleles_are_uppercased_and_complemented() -> None:
    out = lift([snv(1, 301, ea="a", nea="g")])
    assert _destination(out)[1:] == ("T", "C")


@pytest.mark.parametrize("pos", [None, 0])
def test_null_or_nonpositive_position_fails(pos: int | None) -> None:
    with pytest.raises(AssertionError):
        lift([snv(1, 101), snv(1, pos)])


def test_string_chrom_column_fails() -> None:
    variants = frame([snv(1, 101)]).with_columns(
        pl.col(GWASLAB_CHROM_COL).cast(pl.String)
    )
    with pytest.raises(AssertionError):
        liftover_variants(
            variants, toy_segments(), LiftoverColumns(), LiftoverOptions()
        )


def test_min_mapped_fraction_must_be_a_fraction() -> None:
    with pytest.raises(AssertionError):
        LiftoverOptions(min_mapped_fraction=0.0)


def test_destination_collision_drops_every_row_of_the_group() -> None:
    # src0 100 and 600 both lift to chr1 500; same alleles, so the same destination variant
    out = lift([snv(1, 101), snv(1, 601), snv(1, 102)], keep_failed=True)
    assert statuses(out) == ["destination_collision", "destination_collision", "mapped"]
    assert out[GWASLAB_POS_COL].to_list() == [None, None, 502]


def test_same_destination_position_with_different_alleles_both_map() -> None:
    out = lift([snv(1, 101, ea="A", nea="G"), snv(1, 601, ea="C", nea="G")])
    assert out[GWASLAB_POS_COL].to_list() == [501, 501]


def test_categorical_alleles_are_lifted_as_strings() -> None:
    # gwaslab-dumped tables store alleles as Categorical
    variants = frame([snv(1, 301, ea="A", nea="G"), snv(1, 101)]).with_columns(
        pl.col(GWASLAB_EFFECT_ALLELE_COL, GWASLAB_NON_EFFECT_ALLELE_COL).cast(
            pl.Categorical
        )
    )
    out = liftover_variants(
        variants, toy_segments(), LiftoverColumns(), LiftoverOptions()
    )
    assert out[GWASLAB_EFFECT_ALLELE_COL].to_list() == ["T", "A"]
    assert out[GWASLAB_NON_EFFECT_ALLELE_COL].to_list() == ["C", "G"]


def test_marking_collisions_across_calls_restores_input_alleles() -> None:
    # The same reverse-block SNV lifted in two separate calls, as LiftoverTask combines rows
    # from different source chromosomes; each call alone sees no collision.
    one = lift_with_status(
        frame([snv(1, 301, ea="A", nea="G")]),
        toy_segments(),
        LiftoverColumns(),
        LiftoverOptions(),
    )
    marked = mark_destination_collisions(pl.concat([one, one]), LiftoverColumns())
    assert statuses(marked) == ["destination_collision", "destination_collision"]
    assert marked[GWASLAB_POS_COL].to_list() == [None, None]
    assert marked[GWASLAB_EFFECT_ALLELE_COL].to_list() == ["A", "A"]
    assert marked[GWASLAB_NON_EFFECT_ALLELE_COL].to_list() == ["G", "G"]
