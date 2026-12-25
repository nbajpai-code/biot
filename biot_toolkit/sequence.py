"""DNA/RNA sequence analysis and CRISPR-Cas9 SpCas9 sgRNA guide finder."""

from __future__ import annotations

import hashlib
import re
from dataclasses import asdict, dataclass
from typing import Dict, List

_COMPLEMENT = str.maketrans("ACGTRYMKBDHVN", "TGCAYRKMVHDBN")

_CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


@dataclass(frozen=True)
class SequenceMetrics:
    """Summary metrics for a validated nucleotide sequence."""

    length: int
    gc_percent: float
    at_percent: float
    melting_temp_c: float
    molecular_weight_da: float
    base_counts: Dict[str, int]
    sha256: str

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


@dataclass(frozen=True)
class CrisprGuide:
    """Candidate SpCas9 (5'-NGG-3' PAM) 20-nt spacer guide RNA."""

    position: int
    strand: str
    spacer: str
    pam: str
    gc_percent: float
    has_poly_t_terminator: bool
    efficiency_score: float

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


def normalize_dna(seq: str) -> str:
    """Strip whitespace, uppercase, convert RNA U->T, and validate DNA alphabet."""
    cleaned = re.sub(r"\s+", "", seq).upper().replace("U", "T")
    if not cleaned:
        raise ValueError("Sequence cannot be empty.")
    invalid = set(cleaned) - {"A", "C", "G", "T", "N"}
    if invalid:
        raise ValueError(f"Unsupported nucleotide characters: {sorted(invalid)}")
    return cleaned


def reverse_complement(seq: str) -> str:
    """Return the 5'->3' reverse complement of a DNA sequence."""
    cleaned = normalize_dna(seq)
    return cleaned.translate(_COMPLEMENT)[::-1]


def translate_dna(seq: str, stop_at_terminator: bool = False) -> str:
    """Translate a DNA coding sequence in reading frame 0 using standard genetic code."""
    cleaned = normalize_dna(seq)
    residues: List[str] = []
    for i in range(0, len(cleaned) - 2, 3):
        codon = cleaned[i : i + 3]
        aa = _CODON_TABLE.get(codon, "X")
        if stop_at_terminator and aa == "*":
            break
        residues.append(aa)
    return "".join(residues)


def _melting_temp(seq: str) -> float:
    """Wallace rule (<14 nt) or salt-adjusted basic formula (>=14 nt)."""
    a = seq.count("A")
    t = seq.count("T")
    g = seq.count("G")
    c = seq.count("C")
    n = a + t + g + c
    if n == 0:
        return 0.0
    if n < 14:
        return round(2.0 * (a + t) + 4.0 * (g + c), 2)
    return round(64.9 + 41.0 * (g + c - 16.4) / n, 2)


def analyze_dna(seq: str) -> SequenceMetrics:
    """Compute GC/AT percentages, melting temperature, MW (ssDNA Da), and SHA-256."""
    cleaned = normalize_dna(seq)
    counts = {b: cleaned.count(b) for b in ("A", "C", "G", "T", "N")}
    valid = counts["A"] + counts["C"] + counts["G"] + counts["T"]
    gc = round(100.0 * (counts["G"] + counts["C"]) / valid, 2) if valid else 0.0
    at = round(100.0 * (counts["A"] + counts["T"]) / valid, 2) if valid else 0.0
    mw = (
        counts["A"] * 313.21
        + counts["T"] * 304.20
        + counts["C"] * 289.18
        + counts["G"] * 329.21
        + counts["N"] * 308.95
        - 61.96
    )
    digest = hashlib.sha256(cleaned.encode("utf-8")).hexdigest()
    return SequenceMetrics(
        length=len(cleaned),
        gc_percent=gc,
        at_percent=at,
        melting_temp_c=_melting_temp(cleaned),
        molecular_weight_da=round(max(mw, 0.0), 2),
        base_counts=counts,
        sha256=digest,
    )


def _score_spacer(spacer: str) -> float:
    """Heuristic SpCas9 on-target guide score in [0.0, 1.0]."""
    gc = (spacer.count("G") + spacer.count("C")) / len(spacer)
    score = 0.55
    if 0.40 <= gc <= 0.70:
        score += 0.25
    elif 0.30 <= gc <= 0.80:
        score += 0.10
    else:
        score -= 0.20
    if spacer[-1] == "G":
        score += 0.10
    if spacer[-1] == "C":
        score -= 0.05
    if "TTTT" in spacer:
        score -= 0.25
    if "GGGG" in spacer:
        score -= 0.15
    return round(max(0.0, min(1.0, score)), 3)


def find_crispr_guides(seq: str, spacer_len: int = 20) -> List[CrisprGuide]:
    """Scan both strands for SpCas9 5'-NGG-3' PAM sites and rank candidate sgRNAs."""
    if spacer_len < 17 or spacer_len > 25:
        raise ValueError("spacer_len must be between 17 and 25.")
    cleaned = normalize_dna(seq)
    guides: List[CrisprGuide] = []

    for strand, target in (("+", cleaned), ("-", reverse_complement(cleaned))):
        for idx in range(0, len(target) - spacer_len - 2):
            pam = target[idx + spacer_len : idx + spacer_len + 3]
            if len(pam) == 3 and pam[1:] == "GG":
                spacer = target[idx : idx + spacer_len]
                if "N" in spacer or "N" in pam:
                    continue
                gc_pct = round(100.0 * (spacer.count("G") + spacer.count("C")) / spacer_len, 2)
                pos = idx if strand == "+" else len(cleaned) - (idx + spacer_len + 3)
                guides.append(
                    CrisprGuide(
                        position=pos,
                        strand=strand,
                        spacer=spacer,
                        pam=pam,
                        gc_percent=gc_pct,
                        has_poly_t_terminator="TTTT" in spacer,
                        efficiency_score=_score_spacer(spacer),
                    )
                )

    guides.sort(key=lambda g: (-g.efficiency_score, g.position, g.strand))
    return guides
