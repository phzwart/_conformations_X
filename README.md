# A data-centric approach to multi-crystal ensembles

Regular-paper draft (6–8 pages, double-blind, non-archival). Submission deadline: 28 January 2027 (AoE).

Build: `latexmk -pdf rim_conformations_x.tex`

Uses the ICLR 2027 template; the header is overridden to name the workshop.

## Draft markers

- Red `[TODO: …]`: work still to do.
- Orange numbers: values carried over from the Mac1 series runs (`ensemble_tests/summary_K3_final.json` and the step-1 held-out results in the phridge repo). Check each one against the results files before submission.
- Set `\draftfalse` before submission and confirm that nothing red or orange remains.

## Argument

1. Refined-structure variability needs care: restraints couple atoms through the restraint Hessian (four-atom example).
2. A likelihood across the intensities of all crystals separates measured variation from restraint-induced spread.
3. The low-rank likelihood: fixed ground state plus a shared low-rank series, fitted to intensities, with real-space synthesis of each component.
4. Maps and details on Mac1; Mpro sets detectability with crystal count; BioEmu outlined in the Discussion as a route for generative models (untested).

## Open items

1. Figure 1 (done): four-atom model, restrained refinement + coordinate SVD versus difference-map SVD, sequential p-values. The only four-atom result in the paper; the sweeps and ensemble comparisons in `toy/` stay out of it.
2. Mac1: random-basis and permuted-crystal nulls; mode-count curve.
3. Mac1: real-space localisation of the components (Figure 2).
4. Mac1: repeat the coefficient test with a site mask fixed in advance (leakage check) before reporting d².
5. Mpro: strata from the metadata, locked 30% confirmation set, random versus stratified subsampling (Figure 3).
6. Mpro: coordinate-level baseline reimplemented from the published analysis.
7. Mpro dataset reference (`lane_mpro` in `references.bib`), from TJ.
8. Mac1 reference model PDB ID.
9. BioEmu (optional, not in Results): sample the Mac1 construct, place the samples in the crystal, build the fixed basis, score it on held-out crystals against the learned series and a random basis.
