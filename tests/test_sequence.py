"""Unit tests for biot_toolkit.sequence."""

import pytest

from biot_toolkit.sequence import (
    analyze_dna,
    find_crispr_guides,
    reverse_complement,
    translate_dna,
)


def test_reverse_complement_and_rna_normalization() -> None:
    assert reverse_complement("AUGC") == "GCAT"
    assert reverse_complement("atg ccc taa") == "TTAGGGCAT"


def test_translate_dna_and_stop() -> None:
    assert translate_dna("ATGGCCAAATAA") == "MAK*"
    assert translate_dna("ATGGCCAAATAAGGG", stop_at_terminator=True) == "MAK"


def test_analyze_dna_metrics() -> None:
    metrics = analyze_dna("ATGCGCATGCGCATGCGC")
    assert metrics.length == 18
    assert metrics.gc_percent == 66.67
    assert metrics.at_percent == 33.33
    assert metrics.melting_temp_c > 40.0
    assert len(metrics.sha256) == 64


def test_find_crispr_guides_detects_ngg_pam() -> None:
    seq = "ATCGATCGATCGATCGATCGGGGCTAGCTAGCTAGCTAGCTAGG"
    guides = find_crispr_guides(seq)
    assert len(guides) >= 1
    assert all(len(g.spacer) == 20 and g.pam.endswith("GG") for g in guides)
    assert guides[0].efficiency_score >= guides[-1].efficiency_score


def test_invalid_sequence_raises() -> None:
    with pytest.raises(ValueError):
        analyze_dna("ATGBZ")
    with pytest.raises(ValueError):
        find_crispr_guides("ATGC" * 10, spacer_len=10)
