"""Unit tests for biot_toolkit.drug_likeness and CLI."""

import json

import pytest

from biot_toolkit.cli import main
from biot_toolkit.drug_likeness import (
    CompoundDescriptors,
    evaluate_drug_likeness,
    ic50_nm_to_pic50_and_dg,
)


def test_evaluate_drug_likeness_lead_and_high_risk() -> None:
    aspirin = CompoundDescriptors("aspirin", 180.16, 1.19, 1, 4, 3, 63.6)
    res = evaluate_drug_likeness(aspirin)
    assert res.lipinski_pass is True
    assert res.veber_pass is True
    assert res.triage_tier == "LEAD_LIKE"

    heavy = CompoundDescriptors("macrocycle", 780.0, 6.2, 7, 14, 14, 190.0)
    res_heavy = evaluate_drug_likeness(heavy)
    assert res_heavy.lipinski_pass is False
    assert res_heavy.veber_pass is False
    assert res_heavy.triage_tier == "HIGH_RISK"


def test_ic50_conversion() -> None:
    out = ic50_nm_to_pic50_and_dg(10.0)
    assert out["pic50"] == 8.0
    assert -11.5 < out["delta_g_kcal_mol"] < -10.5
    with pytest.raises(ValueError):
        ic50_nm_to_pic50_and_dg(0.0)


def test_cli_outputs_json(capsys: pytest.CaptureFixture[str]) -> None:
    assert main(["analyze-seq", "ATGCGCATGCGC"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["length"] == 12

    assert main(["admet", "--name", "ibuprofen", "--mw", "206.3", "--logp", "3.5", "--hbd", "1", "--hba", "2"]) == 0
    admet_out = json.loads(capsys.readouterr().out)
    assert admet_out["lipinski_pass"] is True
