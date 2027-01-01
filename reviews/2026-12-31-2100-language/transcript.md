### 21:00 author
Asked for a new review branch, and for the paper's language to be checked against the geometry paper and
the accountable experiments paper and brought into line with those.

### 21:20 agent
Both manuscripts cloned read-only and their introductions read in full; the accountable paper's
hand-written LaTeX source was used rather than the retired markdown build. Style measured across all
three rather than judged by impression. The paper already sits inside the range the two set on sentence
length, em-dashes, semicolons, colons, connectives, relative clauses and voice.

Two structural divergences fixed: the contribution was a lettered inline list where both manuscripts use
ordinal sentences, and the introduction lacked the section roadmap both close on. F1, F2.

Two divergences reported and left alone. First person is four to eight times commoner in both
manuscripts, but the author's own rule keeps method steps impersonal and reserves first person for the
authors' own contributions, and both manuscripts put their closing roadmap in the impersonal; the forms
now match even though the count does not. Negation is a third higher than the accountable manuscript,
and the densest instances are the claims themselves. Neither was edited, since acting on either would
have meant writing against the evidence. F3, F4, F5.

### 22:06 author and agent
The fitted model carries three density components that the manuscript never mentions, worth +0.2074 per
observation over the fields against +0.0371 for the fields themselves, and matching the stale Table 1
figure. Proposed describing them as a series gradient approximation to the map-coefficient work; the
author corrected that they are unconstrained, carry no physics and can act as a sink, and that their
purpose is a fast route to gradient maps common to the series. The draft sentence and table rows were
reverted before any commit. Decision: leave the model and the manuscript as they are, since the gradient
framing is not explored here. Interpreting the gradient map itself is named as the test that would change
that. F12.

### 22:52 author
Queried the shrunk against free coefficient rows: "rank 8 random vs fixed? this doesnt make sense",
then asked what the comparison tests at all.
### 23:01 agent
The apparent sign flip was the median of the differences against the difference of the medians. Paired
per crystal, shrinking wins by +2.5e-4 per observation, 26/34 at rank three and 28/34 at rank eight,
which is the direction shrinkage requires and a tie in size. The comparison is a near-null by
construction; the prior-predictive is the test with content. Also found that the coefficient covariance
is absorbed into the basis before scoring, so the coefficients carry unit spread and the paper's appeal
to Psi points at a covariance that has been normalised away.
### 23:03 author
"update the text accordingly; this shows this is a real effect"
### 23:05 agent
Renamed the two table rows for what they do (65d2222, F13). Rewrote the coefficient-prior sentences to
state the tie with its counting, drop the signed difference, and rest the prior-predictive on the fields
with their fitted amplitudes (cf2b6d8, F14).
### 23:10 author
Asked what the prior actually is, and rejected defining the rows in the caption: "no - explain in the
text what is what."
### 23:11 agent
The prior is a zero-mean normal whose covariance is the second moment of the coefficients fitted on the
training crystals of that fold, absorbed into the basis so each coefficient carries unit variance at
scoring. Restored the fixed and random row names as the standard terms and defined both in the paragraph
that makes the comparison. F13, F14.
### 23:12 author
Read the labels as a crystallographer would: "fixed means that you determined them in advance, random
means you picked them somehow", then settled it: "it is either restrained by prior data, or
unrestrained".
### 23:13 agent
Checked the paper's own usage: random carries the scrambled-control sense in ten other places, so the
Table 1 label read as the opposite of the row. Rows now read coefficients restrained by prior data and
coefficients unrestrained, and the paragraph marks the restraint as drawn from data rather than from
stereochemistry, so it does not read against the paper's claim on restraints. Commit 9332b1a (F13).
### 23:15 author
Traced the rank-eight figures with the agent and judged them stale: "i think these are old numbers".
Both entered on 19 December in 3fe158c, the commit that brought the stale Table 1 numbers, and predate
the density row, the layer table and the rebuild on the warp-plus-modifier fit.
### 23:20 author
Asked to see the rank computation as a figure, then: "looks good. i think we can and should use this.
put it in, we can argue about if it gos in main or appendix"
### 23:22 agent
Added the two-panel figure to the layered held-out gains appendix and referenced it from the rank
paragraph, which keeps the main text at eight pages. Commit b8ec7e9 (F16). Placement between main text
and appendix left open at the author's word.
### 23:29 author
"good. put it in" — the redrafted rank claim.
### 23:31 agent
Rewrote the rank-eight claim on the recomputed figures and dropped the axes-disagree clause (c1de8c8,
F15). The longer sentence pushed the main text onto a further page, so the sequential displacement
numbers came out: the figure carries them, and they had come from separate fits and disagreed with it.
Cleared the draft flag (F17). Found that the main text already runs about nine lines past the foot of
page 8 against a six to eight page limit, which predates tonight and needs a cut (F18).
### 23:37 author
"add the rfree thing in the appendix and show that its minimum is elsewhere"
### 23:39 agent
The minimum is not elsewhere: read off the grid with no fitting and no selection, R-free places no
optimum at all, its best value sitting at zero amplitude for 28 of 68 halves and at the largest
amplitudes for 29. The earlier "twice the amplitude" came from a quadratic window and from keeping only
the 16 crystals with an interior minimum. Reported rather than written.
### 23:42 author
On hearing the argmin is bimodal: "bimodal? that is *very* interesting", then approved running the
mechanism test and adding the results.
### 23:45 agent
The split is reproducible, not noise: halves agree in 31 of 34 crystals at slope correlation 0.951. It
is unrelated to the deformation, Spearman +0.17 at p = 0.34 against the likelihood gain. The mechanism
is the sign term already derived in the appendix, confirmed at r = 0.970 between the first-order
prediction and the measured change: the field carries 50.6 per cent of reflections toward their
observations, so R is settled by half a per cent in the count while the likelihood rises in all 68
halves. Corrected the main-text claim and added the appendix paragraph. Commit 1923c2e (F19).
