### 23:56 author
"make a new branch and review the facts and methods as presented"
### 23:58 agent
Branched off the merged main at 0712572. Read the Method and appendices against the code that produced
the reported numbers. Three findings, all on the Method: the within-crystal split is a half and is
stated as a tenth (F1); the series is orthogonal to homogeneous strain by construction, so the
cell-correlated part of the plasticity is projected out per crystal before the fields are estimated,
which the Method leaves unsaid (F2); and the sentence on basis uncertainty does not appear to describe
what the reported fits carry (F3). No change made to the paper: this is a review.
### 00:01 author
"remove numbers in abstract and fix other things as suggested"
### 00:08 agent
Settled F3 before writing it: the word jackknife appears in no source file of the analysis, and the
covariance carried into scoring is the posterior from the estimation step. The claim stood in three
places and all three are corrected; the jackknife standard error of the amplitude over the six folds is
a separate claim and was left alone. Abstract's five checked values taken out (d304e96, F4). Split
stated as a half (b6519ea, F1). Strain orthogonality stated (941fd71, F2). Basis uncertainty described
as what it is (261dd95, F3).
### 00:09 author
"run the calcutions and see what it brings", then "make sure the protocol is sound", then "did we do a
loo fit of the basis vectors and see how it explains the loo crystal?" and "we need a leave onecrystal
out".
### 02:30 agent
Reinstating the jackknife was tested and fails: the modes gain a median +0.049 on held-out crystals, but
five of the six fold fits contain the scored crystal and the fitted coefficients run to five sigma
against their unit prior, so the gain is leakage. Four crystals lose badly, one by half a log unit (R6).
The strict test the author asked for was then run: 34 refits, one per crystal, each trained on the other
33. It reproduces the fold protocol with no significant shift on any layer, the full shared model giving
+0.0984 against +0.0945, paired difference -0.0002 at p = 1.0 (F5, R5). The basis is saturated by 28
crystals, so basis uncertainty is negligible by two independent routes.
### 06:39 author
Asked for Figure 1's atoms to be coloured, carbon yellow, nitrogen blue, oxygen red, with slightly
larger discs, then: "make sure that you save the code, and the figure needs to be SVG as well before you
turn it into PNG."
### 08:14 author
On the arrows in panel a: "Panel A's arrows were a guideline only in terms of the type of perturbations
that we applied... we just made a schematic figure of what is there." Then asked whether the code
producing panel b's vectors is available, since it should come from the perturbed coordinates that were
refined.
### 08:20 agent
The code that drew the figure was gone, so the panels were rebuilt from the saved data, now committed
beside the script. Panel c was drawing panel b's vector, because the stored keys use an earlier
layout's panel letters; corrected against the previous figure. Panel b now recomputes its component
from the refined displacements by SVD, reproducing the stored vector at cos 1.000000. Panel a left as
the schematic the author describes. SVG written first, PNG converted from it. Commit c9a9778 (F6).
### 08:17 author
"Same goes for the gradient maps. Within figure one." — panel c's arrows should likewise come from the
data rather than a stored vector.
### 08:25 agent
Tried and could not: the gradient of the stored leading difference map agrees with the stored shift at
a cosine of 0.38 and 0.36, with per-atom signs disagreeing on half the atoms. The reference density is
not saved and the map drawn in the panel is a different array from the stored leading component
(correlation 0.40 and 0.058). Panel c still reads the stored shift, which matches the published
figure's arrows on three of four atoms. Recorded as F7 with what would be needed to close it.
