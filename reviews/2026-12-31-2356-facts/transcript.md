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
