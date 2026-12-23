## Summary
The abstract was rewritten around the message chosen by the author: independently refined models share restraint-induced errors, so subtle differences between them need care as a source of ensembles. It then traces the effect to the refinement target and presents difference maps as the first step. All numbers are unchanged. The body was not edited, and it does not yet contain the shared coordinate likelihood that the abstract states. The paper compiled (pdflatex and bibtex on a copy, 10 pages, no errors).

## Action items
- [x] `main.tex:42` **Rewrite the abstract around shared errors.** Done in 490855d (F1); wording not yet seen by the author.
- [ ] `main.tex:79` **Add the shared likelihood with a coordinate series.** The abstract states it and the paper has only the structure-factor series (F2).
- [ ] `main.tex:63` **Realign the contribution list.** It lacks the coordinate likelihood and the first-step role of the maps (F3).
- [ ] `main.tex:50` **Cite prior work on restraint-induced bias.** The author regards it as well known (F4).

## Feedback
### Difference maps as the first step
The gradient of the likelihood with respect to the density, at the ground state, is a difference map. The fitted components are a low-rank summary across crystals and are not themselves gradients; the abstract keeps the two apart.

### Restraints
The abstract says that restraints still shape the shared directions, following the author's correction in the session.
