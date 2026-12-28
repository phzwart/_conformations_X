## Summary
The theory developed in the session was written as a new appendix, "Displacement fields and local frames". It adds a displacement field per crystal to the series, separates rigid motion, cell strain and a smooth field from density, defines when displacement modes count as shared, and reads what remains in overlapping windows with frames of their own. Nine statements were checked numerically on synthetic data and hold. Nine references were added; seven were read at the level of the abstract, two by title only. No existing line or number changed, and no results on cyclophilin A were put in the paper. It compiles with `latexmk -pdf main.tex`: 12 pages, no errors.

## Action items
- [x] `main.tex:195` **Add the theory as an appendix.** Done in f1bea5e (F1); wording not yet seen by the author.
- [ ] `general` **Run the joint fit, or describe the staged one with the results.** The target in the appendix is joint, and the calculation so far runs in stages (F3).
- [ ] `main.tex:81` **Point to the appendix from the Method.** The main text gives no route to it yet (F2).

## Feedback
### Density that travels with the displacement
In conversation the model was written as density evaluated at the displaced position. The appendix uses the form in which density is carried along, so an atom keeps its electrons where the field stretches. This is also what the calculation does, since it moves atoms. The two forms differ to first order by the ground-state density times the divergence of the field.

### Displacement before density
A smooth field and a density component along its tangent are the same to first order. The appendix assigns the overlap to displacement. The opposite choice is possible and would report more change of shape.

### Strain and the unit cell
A molecule that follows its lattice and an error in the recorded cell give identical strain. The text says so, and the results section will need the same caution.

### Order relative to the open review branch
This branch starts from `main`, so it refers only to sections present there. The branch `review/2026-12-23-1310-abstract` adds a series likelihood in coordinates; once both are merged, the displacement modes can refer to it.
