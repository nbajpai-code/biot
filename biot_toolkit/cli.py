"""Zero-dependency CLI for biot-toolkit."""

from __future__ import annotations

import argparse
import json
from typing import List, Optional

from biot_toolkit.__version__ import __version__
from biot_toolkit.drug_likeness import (
    CompoundDescriptors,
    evaluate_drug_likeness,
    ic50_nm_to_pic50_and_dg,
)
from biot_toolkit.sequence import analyze_dna, find_crispr_guides


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="biot-cli", description="Biotechnology & Computational Biology CLI")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    seq_p = sub.add_parser("analyze-seq", help="Compute GC%, Tm, MW, and SHA-256 for DNA/RNA")
    seq_p.add_argument("sequence", help="DNA or RNA nucleotide sequence")

    crispr_p = sub.add_parser("find-guides", help="Scan DNA for SpCas9 5'-NGG-3' CRISPR sgRNAs")
    crispr_p.add_argument("sequence", help="Target DNA sequence")
    crispr_p.add_argument("--top", type=int, default=5, help="Maximum candidate guides to output")

    admet_p = sub.add_parser("admet", help="Evaluate Lipinski/Veber drug-likeness for a compound")
    admet_p.add_argument("--name", default="candidate", help="Compound name")
    admet_p.add_argument("--mw", type=float, required=True, help="Molecular weight (Da)")
    admet_p.add_argument("--logp", type=float, required=True, help="Octanol-water partition coefficient")
    admet_p.add_argument("--hbd", type=int, required=True, help="Hydrogen bond donors")
    admet_p.add_argument("--hba", type=int, required=True, help="Hydrogen bond acceptors")
    admet_p.add_argument("--rotb", type=int, default=4, help="Rotatable bonds")
    admet_p.add_argument("--tpsa", type=float, default=75.0, help="Topological polar surface area (A^2)")

    aff_p = sub.add_parser("affinity", help="Convert IC50/Ki (nM) to pIC50 and deltaG (kcal/mol)")
    aff_p.add_argument("ic50_nm", type=float, help="IC50 or Ki value in nanomolar (nM)")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "analyze-seq":
        print(json.dumps(analyze_dna(args.sequence).to_dict(), indent=2))
    elif args.command == "find-guides":
        guides = find_crispr_guides(args.sequence)[: max(1, args.top)]
        print(json.dumps([g.to_dict() for g in guides], indent=2))
    elif args.command == "admet":
        comp = CompoundDescriptors(
            name=args.name,
            molecular_weight_da=args.mw,
            logp=args.logp,
            h_bond_donors=args.hbd,
            h_bond_acceptors=args.hba,
            rotatable_bonds=args.rotb,
            tpsa_a2=args.tpsa,
        )
        print(json.dumps(evaluate_drug_likeness(comp).to_dict(), indent=2))
    elif args.command == "affinity":
        print(json.dumps(ic50_nm_to_pic50_and_dg(args.ic50_nm), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
