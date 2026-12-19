# Provenance of deposited Mac1 models

Reproduces the archive paragraph of the Introduction and its description in the Data appendix.

1. `candidate_ids.json`: the 1302 PDB IDs returned by RCSB PDB full-text searches for "macrodomain" (and variants), restricted to UniProt P0DTD1 and X-ray diffraction, on 2026-12-19.
2. Deposited mmCIF files come from RCSB PDB; PDB-REDO final models from `https://pdb-redo.eu/db/<id>/<id>_final.cif`. Neither is stored here.
3. `python mac1_provenance.py <deposited_dir> <pdbredo_dir> results/` writes:
   - `results/entries.csv`: the 1187 P4_3 entries with deposition date, group deposition ID, author set, resolution, R-free.
   - `results/provenance_r2.csv`: variance share explained by group deposition ID, deposition month and author set, with permutation nulls and participation ratios, for deposited and PDB-REDO models.
   - `results/silhouette.csv`, `results/clusters.csv`, `results/clusters_pdbredo.csv`, `results/summary.csv`.

Requires gemmi, numpy, pandas, scipy, scikit-learn.

Differences from the earlier exploratory analysis: all 1187 P4_3 entries are used (earlier: up to 60 per deposition month, 478 entries), so provenance shares are 0.71-0.73 here against 0.74-0.83 there, and PDB-REDO leaves them at 0.68-0.70 here against 0.46 for author set there.
