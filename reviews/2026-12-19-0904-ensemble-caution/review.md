## Summary
The two-model ensemble fits of the four-atom system (toy/ensemble_fit.py) were turned into a cautionary note in the Introduction. Two sentences were added at the end of the Figure 1 paragraph: two-model refinement splits along the shear whatever the heterogeneity in the crystal, the split lowers the likelihood of replicate data, and physical-looking motion can arise where a permissive restraint landscape meets the likelihood target. No numbers were added. The paper compiles (latexmk -pdf main.tex, 10 pages).

## Action items
- [x] `main.tex:59` **Add a cautionary note on two-model refinement after the Figure 1 discussion.** The author wants the ensemble result to read as a caution, not as a verdict on ensemble refinement. Done in commit 09667285b4cccee85169a3fa418ce6f6f94d8f0c (F1).

## Feedback
### Scope of the caution
The result rests on one system, one resolution (2.0 Å) and one noise level (mean I/σ(I) of 3). The sentence states what happens and where it comes from, without a claim about ensemble methods at large.
