"""Lipinski Rule of 5, Veber oral bioavailability, and binding affinity ADMET triage."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Dict, List


@dataclass(frozen=True)
class CompoundDescriptors:
    """Physicochemical descriptors for small-molecule drug-likeness screening."""

    name: str
    molecular_weight_da: float
    logp: float
    h_bond_donors: int
    h_bond_acceptors: int
    rotatable_bonds: int
    tpsa_a2: float


@dataclass(frozen=True)
class DrugLikenessReport:
    """Lipinski/Veber rule evaluation and oral bioavailability triage scorecard."""

    name: str
    lipinski_violations: List[str]
    lipinski_pass: bool
    veber_pass: bool
    admet_score: float
    triage_tier: str

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


def evaluate_drug_likeness(compound: CompoundDescriptors) -> DrugLikenessReport:
    """Apply Lipinski Rule of 5 and Veber oral bioavailability rules."""
    if compound.molecular_weight_da <= 0:
        raise ValueError("molecular_weight_da must be positive.")
    if compound.h_bond_donors < 0 or compound.h_bond_acceptors < 0:
        raise ValueError("H-bond counts must be non-negative.")

    violations: List[str] = []
    if compound.molecular_weight_da > 500.0:
        violations.append("MW > 500 Da")
    if compound.logp > 5.0:
        violations.append("LogP > 5.0")
    if compound.h_bond_donors > 5:
        violations.append("HBD > 5")
    if compound.h_bond_acceptors > 10:
        violations.append("HBA > 10")

    lipinski_pass = len(violations) <= 1
    veber_pass = compound.rotatable_bonds <= 10 and compound.tpsa_a2 <= 140.0

    score = 1.0 - 0.18 * len(violations)
    if not veber_pass:
        score -= 0.15
    if compound.logp < -0.5 or compound.logp > 5.0:
        score -= 0.08
    admet_score = round(max(0.0, min(1.0, score)), 3)
    tier = "LEAD_LIKE" if admet_score >= 0.85 else ("DRUG_LIKE" if admet_score >= 0.65 else "HIGH_RISK")

    return DrugLikenessReport(
        name=compound.name,
        lipinski_violations=violations,
        lipinski_pass=lipinski_pass,
        veber_pass=veber_pass,
        admet_score=admet_score,
        triage_tier=tier,
    )


def ic50_nm_to_pic50_and_dg(ic50_nm: float, temperature_k: float = 298.15) -> Dict[str, float]:
    """Convert IC50/Ki (nM) to pIC50 and estimated Gibbs binding free energy ΔG (kcal/mol)."""
    if ic50_nm <= 0:
        raise ValueError("ic50_nm must be positive.")
    if temperature_k <= 0:
        raise ValueError("temperature_k must be positive.")
    molar = ic50_nm * 1e-9
    pic50 = -math.log10(molar)
    # R = 1.98720425864083e-3 kcal/(mol*K)
    dg_kcal = 1.98720425864083e-3 * temperature_k * math.log(molar)
    return {
        "ic50_nm": round(ic50_nm, 4),
        "pic50": round(pic50, 3),
        "delta_g_kcal_mol": round(dg_kcal, 3),
    }
