## Summary
The theory developed in the session was written as a new appendix, "Displacement fields and local frames". It adds a displacement field per crystal to the series, separates rigid motion, cell strain and a smooth field from density, defines when displacement modes count as shared, and reads what remains in overlapping windows with frames of their own. Nine statements were checked numerically on synthetic data and hold. Nine references were added; seven were read at the level of the abstract, two by title only. No existing number changed. At the author's request the session then finished the analysis of cyclophilin A and added it as a second appendix, with controls, and extended the theory so that displacement and density are two series with one coefficient distribution. It compiles with `latexmk -pdf main.tex`: 18 pages, no errors.

## Action items
- [x] `main.tex:195` **Add the theory as an appendix.** Done in f1bea5e (F1); wording not yet seen by the author.
- [x] `general` **Run the joint fit.** Done; text in cef65b8 (F3).
- [x] `general` **Write displacement as a series and the cell change as a known field.** Done in b4f4db6 (F4).
- [x] `general` **Add the cyclophilin A example.** Done in 9cc0e3e (F5); wording not yet seen by the author.
- [x] `general` **Lead with native motion and test its plausibility.** Done in 9660a18 (F7); wording not yet seen by the author.
- [ ] `general` **Decide how much of the example goes to the main text.** The native figure is proposed for it.
- [ ] `main.tex:81` **Point to the appendix from the Method.** The main text gives no route to it yet (F2).

## Feedback
### What the example supports
The native crystals share a collective motion of about 0.01 A. It predicts crystals left out, agrees with the low normal modes of the fold, and accounts for more variation in ten other crystals than random smooth motion does. Mode 1 agrees with the normal modes in every version of the network, mode 2 in some. The mutants serve as a control: an ordinary difference map shows the same sites.

### Corrected during the session
The statement that no native residue changes shape holds for atoms that move or appear. An ordinary difference map shows a loss of density at Cys52 in 6U5E, which the window scan absorbs into the B factor; the text now says so. Leu90 was named as a candidate from an earlier version of the local analysis and falls to 1.8 in the stitched one. A first run suggested that smooth modes alone lower the score of a crystal left out; with the mean held fixed they raise it, and the loss came from additional rounds on the mean.

### Density that travels with the displacement
In conversation the model was written as density evaluated at the displaced position. The appendix uses the form in which density is carried along, so an atom keeps its electrons where the field stretches. This is also what the calculation does, since it moves atoms. The two forms differ to first order by the ground-state density times the divergence of the field.

### Displacement before density
A smooth field and a density component along its tangent are the same to first order. The appendix assigns the overlap to displacement. The opposite choice is possible and would report more change of shape.

### Strain and the unit cell
A molecule that follows its lattice and an error in the recorded cell give identical strain. The text says so, and the results section will need the same caution.

### Order relative to the open review branch
This branch starts from `main`, so it refers only to sections present there. The branch `review/2026-12-23-1310-abstract` adds a series likelihood in coordinates; once both are merged, the displacement modes can refer to it.
