# Changelog

All notable changes to **biot** (`biot-toolkit`) are documented in this file.
This project follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-12-25

### Added
- **DNA/RNA Sequence & CRISPR-Cas9 sgRNA Toolkit (`biot_toolkit/sequence.py`, #2):** Zero-dependency nucleotide validator, reverse complement, standard codon translation, Wallace/salt-adjusted melting temperature, ssDNA molecular weight, SHA-256 sequence digest, and bidirectional SpCas9 (`5'-NGG-3'` PAM) sgRNA guide finder.
- **ADMET Drug-Likeness Scorer & CLI (`biot_toolkit/drug_likeness.py`, `biot_toolkit/cli.py`, #3):** Lipinski Rule of 5, Veber oral bioavailability evaluation, IC50/Ki to pIC50 & Gibbs free energy (ΔG) converter, and `biot-cli` entrypoint.
- **CI, SAST & Automated Packaging (`.github/workflows/ci.yml`, `.github/workflows/release.yml`):** Ruff lint, Bandit SAST, pytest test suite, and automated wheel/sdist/`SHA256SUMS.txt` GitHub Releases.
