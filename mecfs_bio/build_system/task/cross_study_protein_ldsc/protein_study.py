"""
A proteomic GWAS database, seen through the interface a cross-study comparison needs.

Each concrete study (one leaf per database) knows its own variant index, how to read assays'
z-scores and sample sizes at chosen index rows, each assay's UniProt accession, and each assay's
gene window. The comparison machinery is written against this interface only, so adding a study
means adding a leaf.
"""

from abc import ABC, abstractmethod
from collections.abc import Sequence

import numpy as np
from attrs import frozen

from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval


@frozen(slots=True)
class AssayBatch:
    """
    K assays read at S index rows.

    z: (S, K) float. Signed z-score BETA/SE, oriented to the study's own index effect allele,
        NaN where the assay lacks the variant.
    n: (S, K) float. Sample size; may be a read-only broadcast view.
    """

    z: np.ndarray
    n: np.ndarray

    def __attrs_post_init__(self) -> None:
        assert self.z.ndim == 2, f"z must be (S, K), got shape {self.z.shape}"
        assert self.n.shape == self.z.shape, (
            f"n shape {self.n.shape} must match z shape {self.z.shape}"
        )
        assert self.z.dtype.kind == "f", f"z must be float, got {self.z.dtype}"
        assert self.n.dtype.kind == "f", f"n must be float, got {self.n.dtype}"


class ProteinStudy(ABC):
    """One proteomic GWAS database. Assays are identified by the study's own assay id."""

    @property
    @abstractmethod
    def study_name(self) -> str:
        """Lower snake case name used to prefix this study's output columns, e.g. "ppp"."""

    @property
    @abstractmethod
    def index_task(self) -> Task:
        """The variant index every assay's slim file is row-aligned to."""

    @property
    @abstractmethod
    def genome_build(self) -> GenomeBuild:
        """The genome build of the index positions and gene windows."""

    @abstractmethod
    def deps(self) -> list[Task]:
        """Every task the study's reads depend on, including index_task."""

    @abstractmethod
    def assay_to_uniprot(self) -> dict[str, str]:
        """Assay id -> UniProt accession for every assay, from task identities (no fetch)."""

    @abstractmethod
    def read_assays(
        self, assay_ids: Sequence[str], row_pos: np.ndarray, fetch: Fetch
    ) -> AssayBatch:
        """
        Read the given assays at the index rows, in assay_ids order. Fails with an
        AssertionError naming any unknown assay id.

        row_pos: (S,) int. Rows of the study's variant index to read.
        """

    @abstractmethod
    def gene_windows(self, fetch: Fetch) -> dict[str, GenomicInterval]:
        """Assay id -> its gene's interval; assays without coordinates are absent."""


def assert_known_assays(assay_ids: Sequence[str], known: set[str]) -> None:
    """Fail naming up to 5 assay ids absent from known."""
    missing = [a for a in assay_ids if a not in known]
    assert not missing, f"{len(missing)} unknown assay ids, e.g. {missing[:5]}"


def broadcast_assay_n(n_per_assay: Sequence[float], n_rows: int) -> np.ndarray:
    """Per-assay constant N as a read-only broadcast view.

    Returns: (n_rows, K) float. Column k is n_per_assay[k] on every row.
    """
    return np.broadcast_to(
        np.asarray(n_per_assay, dtype=float), (n_rows, len(n_per_assay))
    )
