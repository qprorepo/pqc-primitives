# Changelog

## 2026-12-13 - initial repository assembly
- Assembled from the author's project folder "Revised LaTeX project v6 circuits".
- Renamed `#sim_code` to `sim_code`, `#verification_report.json` to `verification_report.json`, moved the two author notes to `docs/`.
- `sim_code/style.py`: `save()` creates its output directory and honours `PQC_FIG_OUT` (default `out`, previously required a pre-existing `out/`).
- `sim_code/build_circuits.py`: default output directory changed from `../circuits` to `../build/circuits` (override `PQC_CIRCUITS_OUT`),
  so the hand-edited manuscript files in `circuits/` cannot be overwritten by accident.
- `sim_code/legacy/splice.py`: moved unchanged, provenance header added.
- Added: `README.md`, `Makefile`, `requirements.txt`, `tools/`, `docs/REPRODUCIBILITY.md`, `docs/KNOWN_ISSUES.md`, `LICENSE`, `LICENSE-CONTENT.md`, `CITATION.cff`, `.gitignore`.
- No manuscript text, equation, figure or data file was altered.
- Verified in a clean copy: `make check` -> Figures 8-13 pixel-identical to the shipped PDFs; circuit verification report identical.

## 2026-12-13 - manuscript back matter
- `\coderepo` set to https://github.com/qprorepo/pqc-primitives; removed the unused DOI placeholder macro.
- Data Availability statement rewritten to list only the repository contents (Figs. 8-13 scripts, circuit code and sources, pgfplots sources, README); Zenodo sentence removed.
- Author contributions rewritten in MDPI CRediT format (S.R.S.).
