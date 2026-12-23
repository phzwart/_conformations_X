## Summary
The abstract was rewritten around the message chosen by the author: independently refined models share restraint-induced errors, so subtle differences between them need care as a source of ensembles. The body was then brought up to it. A new section carries one likelihood for the whole series, with a perturbative coordinate series around a single ground-state model, one restraint term, and the first-order link through the derivative of the transform to the structure-factor components already fitted in the Method; the gradient at the ground state is a difference map, which places the existing map work as the leading term. Supporting literature on restraint-governed spread was cited, a paragraph was added on what the couplings mean for generative models trained on deposited structures, and the contribution list was realigned. No number in the paper changed. The paper compiled, 11 pages, no errors.

## Action items
- [ ] `general` **Decide where the whitened-fit results belong.** The abstract and Section 2 describe a fit whose only demonstration is the four-atom system, which the paper confines to Figure 1 (F8).
- [x] `general` **Check the two new mathematical statements numerically.** Done in 11ebfde: the whitened fit recovers the planted shear and rejects the static case against a bootstrap null (F6).
- [x] `main.tex:42` **Rewrite the abstract around shared errors.** Done in 490855d (F1); wording not yet seen by the author.
- [x] `main.tex:79` **Add the shared series likelihood.** Done in 001386f, with the algebra in a new appendix (F2).
- [x] `main.tex:61` **Say what the couplings mean for generative models.** Done in 7bcb7d0 (F5).
- [x] `main.tex:50` **Cite the prior work on restraint-governed spread.** Done in 8cbb5a4 (F4).
- [x] `main.tex:63` **Realign the contribution list.** Done in cb6fc11 (F3).
- [ ] `general` **Replace the preprint DOI of Fan et al. (2024) with the journal DOI.** The journal version is J. Chem. Inf. Model. 64, 8414-8426; its DOI did not resolve in the check, so the verified preprint DOI stands, with a note in the bibliography.

## Feedback
### Where the maps sit in the argument
The gradient of the likelihood with respect to the model density at the ground state is a difference map, so a decomposition of difference maps across crystals reads the leading term of the series. The fitted components are a low-rank summary across many crystals and are not themselves gradients; the text keeps the two apart.

### Restraints
The section states that restraints keep their influence, through one term common to the series, following the author's correction in the session.

### Training data for ensemble generators
Published work treats chains of one protein, grouped and clustered, as the reference ensembles for scoring generative models, and treats the conformational distribution of the archive as a target to be matched once its sampling bias is reweighted. No peer-reviewed study was found that adapts a structure model to one protein from its own series of crystal structures; the published low-$n$ fine-tuning cases are company reports, left in the text as a decision for the author.
