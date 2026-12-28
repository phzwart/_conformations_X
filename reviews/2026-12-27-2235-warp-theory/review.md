## Summary
The theory developed in the session was written as a new appendix, "Displacement fields and local frames". It adds a displacement field per crystal to the series, separates rigid motion, cell strain and a smooth field from density, defines when displacement modes count as shared, and reads what remains in overlapping windows with frames of their own. Nine statements were checked numerically on synthetic data and hold. Nine references were added; seven were read at the level of the abstract, two by title only. No existing number changed. At the author's request the session then finished the analysis of cyclophilin A and added it as a second appendix, with controls, and extended the theory so that displacement and density are two series with one coefficient distribution. In the last round the Method became one series with two parts, movement and density, the errors of the crystals are estimated from the marginal likelihood, all layers were refitted and scored with the full intensity likelihood, and the four-atom example is read with the same series. It compiles with `latexmk -pdf main.tex`: 21 pages, no errors. Mac1 was then analysed with movement and density together, which fills Figure 2 and adds an appendix.

## Action items
- [x] `main.tex:195` **Add the theory as an appendix.** Done in f1bea5e (F1); wording not yet seen by the author.
- [x] `general` **Run the joint fit.** Done; text in cef65b8 (F3).
- [x] `general` **Write displacement as a series and the cell change as a known field.** Done in b4f4db6 (F4).
- [x] `general` **Add the cyclophilin A example.** Done in 9cc0e3e (F5); wording not yet seen by the author.
- [x] `general` **Lead with native motion and test its plausibility.** Done in 9660a18 (F7); wording not yet seen by the author.
- [ ] `general` **Decide how much of the example goes to the main text.** The native figure is proposed for it.
- [x] `main.tex:81` **Write the Method as one series with two parts.** Done (F9, F2); wording not yet seen by the author.
- [x] `general` **Estimate the crystal errors properly and refit.** Done (F8); numbers of the example changed.
- [x] `general` **Read the four atoms with the same series.** Done (F10).
- [x] `main.tex:95` **Fit movement in Mac1.** Done in 6ccf5f1 (F11); wording not yet seen by the author.
- [x] `main.tex:95` **Cite the source of the Mac1 data.** Done in e1d2713 (F12); that the 34 crystals are DMSO-only is inferred from the deposits and should be checked against the paper.
- [x] `general` **Say that a cell error looks like a stretch.** Done in 419d967 (F13).
- [ ] `general` **Bring Table 1 and Table 4 to one resolution.** Table 1 is at 2.5 A and Table 4 at 2.0 A.
- [ ] `general` **Find the source of what the crystals share beyond movement.** It predicts as well as movement does and has no place in the molecule.
- [ ] `general` **Rerun windows, difference maps and mutant scan on the refit.** They rest on the earlier staged fit; the modes of the two fits overlap by 0.96.
- [ ] `main.tex:39` **Adjust the abstract.** It still describes the density series alone; left alone because of the open abstract branch.

## Feedback
### What the example supports
Movement predicts crystals left out in every layer: rigid motion with B, strain, and two shared smooth modes. The modes agree with the low normal modes of the fold and with the variation of ten other crystals; mode 1 follows temperature there. The crystals also resemble each other beyond movement, by about as much, and that part spreads evenly through the cell.

### What Mac1 supports
Two shared smooth modes predict every crystal left out, and the density components of the earlier fit arrange the crystals along the same directions. Simulations show that neither kind of change passes for the other. For prediction alone, movement with three density components equals five density components, so the case for movement rests on its plausibility and on the simulations. Mode 1 follows cell length c and overall B; the cause is open. Two crystals, UCSF-P0102 and UCSF-P0113, define much of mode 2. The two molecules move differently.

### Merging with the abstract branch
The Mac1 appendix stands before the ligand appendix, inside a region where `review/2026-12-23-1310-abstract` also adds text; keep both sides.

### Four atoms
Refined one by one, datasets of an unchanging structure show a shear in 20 of 20 replicates. Fitted together without restraints they show movement in 2 of 20, and in 20 of 20 when a shear is imposed. One sentence in the appendix records that an occupancy change of one atom is described as movement at 2.0 A.

### Receipt numbers
The messages of commits 0aaf891, fb2843e and c5f77e7 name receipts one lower than their final numbers: R42 to R51 there are R43 to R52 here.

### Corrected during the session
The earlier joint fit let the error of one crystal fall to zero. A first reading of the refit, that density adds almost nothing, was also wrong: with the deviations of single crystals as components the gain is 0.0439. The statement that no native residue changes shape holds for atoms that move or appear. An ordinary difference map shows a loss of density at Cys52 in 6U5E, which the window scan absorbs into the B factor; the text now says so. Leu90 was named as a candidate from an earlier version of the local analysis and falls to 1.8 in the stitched one. A first run suggested that smooth modes alone lower the score of a crystal left out; with the mean held fixed they raise it, and the loss came from additional rounds on the mean.

### Density that travels with the displacement
In conversation the model was written as density evaluated at the displaced position. The appendix uses the form in which density is carried along, so an atom keeps its electrons where the field stretches. This is also what the calculation does, since it moves atoms. The two forms differ to first order by the ground-state density times the divergence of the field.

### Displacement before density
A smooth field and a density component along its tangent are the same to first order. The appendix assigns the overlap to displacement. The opposite choice is possible and would report more change of shape.

### Strain and the unit cell
A molecule that follows its lattice and an error in the recorded cell give identical strain. The text says so, and the results section will need the same caution.

### Order relative to the open review branch
This branch starts from `main`, so it refers only to sections present there. The branch `review/2026-12-23-1310-abstract` adds a series likelihood in coordinates; once both are merged, the displacement modes can refer to it.
