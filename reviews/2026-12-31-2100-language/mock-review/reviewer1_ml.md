# Reviewer 1 — machine learning and statistics

**Venue:** Conformations + X workshop, ICLR 2027 (non-archival, 6–8 pages)
**Paper:** *A data-centric approach to multi-crystal ensembles*

## Summary

The paper argues that reading conformational plasticity from a series of independently refined
crystal structures is unsound, because stereochemical restraints fill the data's null space the
same way in every crystal, so a model population spreads along restraint-soft modes whether or not
anything moved. It proposes to work on the intensities instead: a fixed ground state plus a shared
low-rank basis of structure-factor perturbations with per-crystal random coefficients — probabilistic
PCA with a spiked covariance under a heteroscedastic intensity likelihood with missing entries —
estimated by EM with the coefficients integrated out by a Laplace approximation. The claim is
supported by (i) a two-dimensional urea simulation with a planted rocking motion and a matched
fixed arm, where restrained refinement is significant in *both* arms at the floor of the test
(below 0.0002) and returns the same direction either way (cosine 0.999), while the
intensity-side readouts separate the arms; and (ii) 34 DMSO-only Mac1 crystals, where the series
resolves three displacement and three order ("modifier") fields, amplitude 0.0075 Å rms per atom,
agreeing with independently refined models at a mean cosine of 0.28 against −0.02 under 20000
label derangements (8.4 null SD), transferring to eight fragment-bound crystals that entered no
fit, and carrying a net radial component at crystal contacts (0.160 and 0.167 against 0.063 for
matched-smoothness random fields, p = 0.004).

My overall judgement: the modelling idea is right for this audience, the null design is better than
most papers in this space, and the paper is unusually willing to report what came back empty
(Sec. 4 "What the checks reject", the ADP comparison, the rank disagreement). Two things hold me
back from a higher score — one internal inconsistency of about an order of magnitude between
Table 1 and Table 3 that I could not resolve from the text, and a set of component-level claims
that I do not think the estimator identifies.

## Strengths

1. **The negative control is the paper's best asset.** Figure 1 runs 2000 crystals in each of two
   arms differing only in whether the 0.199 Å rock is present, and shows restrained refinement
   calling a motion in the fixed arm at the test floor, with the two arms' recovered directions
   agreeing at cosine 0.999. A paper that demonstrates its critique rather than asserting it,
   and that builds in an arm where the right answer is "nothing", is doing the thing workshops
   should reward. The accompanying analysis in App. D is concrete: the sandwich covariance
   (A + w_r H_r)^{-1} A (A + w_r H_r)^{-1}, the observation that noise concentrates in the softest
   restraint modes as α falls, and — the part I found genuinely illuminating — that whitening
   cannot rescue the restrained estimator because the same factor that shrinks the noise shrinks
   the signal, so the test is "calibrated without being sensitive".

2. **The whitening diagnostic is exactly right and is reported against the authors' own interest.**
   App. D shows that leaving the coefficients unwhitened makes the leading component recover the
   softest eigenvector of A at cosine 0.996, and that whitening returns the shares to
   0.216 / 0.205 / 0.200 against thresholds 0.220 / 0.211 / 0.204 — nothing called. That is the
   correct null for a fitted-coefficient decomposition and the paper states when it fires.

3. **Matched-dimension randomised fields are the right first-order control for parameter count.**
   Table 3's lower block (randomised displacement fields −0.0001, improving 14/34; randomised
   modifier fields +0.0009, 20/34) is what makes the +0.0199 and +0.0153 gains interpretable at all,
   since the held-out-crystal protocol fits per-crystal quantities on half the crystal's own
   reflections. Without this row I would discount the whole table; with it, the gain is in the
   directions the fields occupy rather than in the flexibility they buy.

4. **Honest about the rank disagreement.** Sec. 3.1 states plainly that the sequential rule does
   not stop at three (fourth displacement component +0.0009 in 27/34, fourth modifier +0.0005 in
   29/34, each positive in all six folds), that three is a deliberate truncation "below what that
   rule licenses", and that "two held-out axes therefore disagree, reflections favouring the lower
   rank and crystals the higher one". Many papers would have reported only the axis that agreed
   with the chosen rank. See Weakness 3 for what is still missing, but on the narrow question of
   *honesty* I do not think this is having it both ways.

5. **Fold-level as well as crystal-level inference.** App. C notes that "crystals held out of the
   same fold share its fitted fields" and reports the conservative fold-level sign test
   (six of six, p = 0.016) alongside the per-crystal one. That is the right instinct about the unit
   of analysis, and it is stated rather than buried.

6. **The R-free appendix is a real contribution, not padding.** The weight decomposition — R-free's
   quintile shares 0.194 / 0.192 / 0.193 / 0.202 / 0.219 against the likelihood's
   0.287 / 0.225 / 0.185 / 0.164 / 0.139 — is a clean explanation of why R-free is insensitive here,
   and it is accompanied by the right caveat that the Neyman–Pearson optimality holds for the
   fixed-nuisance pair and only approximately for what is computed. I checked the internal
   arithmetic: 117 log units over 5410 reflections = 0.0216 per observation, matching G = 0.02158;
   both quintile sets sum to 1.000; 0.287/0.139 = 2.06, reported as 2.1. These hold.

7. **A negative-results paragraph with a sensitivity bound.** "What the checks reject" reports the
   literature-overlap claim collapsing once the termini are set aside and the reference B is
   controlled for (p = 0.049 → combined p = 0.14), B99–B107 reducing to B102 alone, and the ADP
   comparison returning nothing *with* a bound on what it could have seen ("a null spread of 0.019
   bounds what that comparison could have seen at some eight per cent"). Reporting the power of a
   null result is rare and should be said out loud.

## Weaknesses

**1. Table 1 and Table 3 disagree by about an order of magnitude on the same quantity, and I
cannot reconcile them from the text. (Major.)**

Table 1 reports, for K = 3, a median held-out-crystal gain of +0.200 (fixed coefficients) and
+0.201 (random), in log-likelihood per observation "over the ground state alone (K = 0)", with
held-out-reflection gains +0.168 / +0.175 and +0.163 / +0.159.

Table 3 scores the same model on the same held-out crystals, layer by layer, in the same units.
Its chain is internally consistent — 1.9019 → +0.0501 → 1.9520 → +0.0229 → 1.9749 → +0.0116 →
1.9864 → +0.0057 → 1.9921 → +0.0027 → 1.9948 → +0.0019 → 1.9967 → +0.0110 → 2.0077 → +0.0033 →
2.0110 → +0.0010 → 2.0120, and the summary rows follow (1.9948 − 1.9749 = +0.0199;
2.0120 − 1.9967 = +0.0153). But the *total* from "Scale and B" to the full model is 0.1101, of
which rigid motion and strain take 0.0730, leaving 0.0371 for the three displacement fields, the
per-copy contrast and the three modifier fields together — and 0.0352 for the six fields proper.
On no reading I can construct does this reach +0.200:

- if K = 0 includes scale, B, rigid and strain, the K = 3 gain should be ≈ +0.037;
- if K = 0 excludes rigid and strain, ≈ +0.110;
- neither is +0.200, and +0.168 on reflections is not reached either.

App. E independently corroborates the Table 3 scale and not the Table 1 scale: the displacement
field at its fitted amplitude is worth G = 0.02158 per observation, which sits next to Table 3's
+0.0199 for three displacement fields and roughly 10× below Table 1's +0.200. I also note the
near-coincidence of digits (+0.200/+0.201 against +0.0199) which makes a transcription or
units slip more likely than a substantive error. But as the paper stands, the headline table and
the two appendix computations do not describe the same numbers, and a reader cannot tell which
scale the claims live on. This is the single thing I would most want fixed.

**2. The per-component claims are, as far as I can tell, not identified by the estimator. (Major.)**

Three separate statements in the paper depend on the individual components being well defined:
Fig. 2(a,b) draws "the leading displacement field" and "the leading modifier field"; Sec. 3.1's
lattice paragraph reports the radial contact alignment per component (0.160 for the leading field,
0.167 for the second, "the third is consistent with that null"); and Table 3 assigns separate
held-out gains to fields 1, 2 and 3. But:

- PPCA identifies the *subspace*, not the basis within it, except through the spectrum of Ψ. The
  paper reports the three retained directions as carrying 34, 33 and 32 per cent of the coefficient
  correlation. At that degeneracy the within-subspace rotation is essentially free, so "the leading
  field", "the second" and "the third" are not well-defined objects and a per-component claim is a
  claim about an arbitrary frame.
- Worse, I suspect that 34/33/32 is not evidence of anything: the Method says "Each component is
  rescaled so that its coefficients match their prior", which would make the retained coefficient
  covariance isotropic *by construction*. If so, the sentence "The fitted coefficients say as much
  on their own: their spread collapses onto three directions carrying 34, 33 and 32 per cent of the
  correlation" is close to circular as support for rank three — the informative part is only the
  1, 0, 0 for the three collapsed directions, and even that is conditional on having fitted at K = 6.
  I may be misreading the rescaling; if I am, say so explicitly in the text, because as written it
  reads as tautological.
- And the two readings sit badly together: 34/33/32 says near-degenerate, while Table 3's
  +0.0116 / +0.0057 / +0.0027 says a factor of four between the first and third field. Both cannot
  be the right summary of the same spectrum.

The honest fix is small: report Ψ's diagonal in physical units, state whether components are
ordered by anything other than the fitting order, and either drop the per-component claims or
show they survive a rotation within the retained subspace.

**3. Rank three is a choice that is never validated, and no headline number is shown to be
insensitive to it. (Major.)**

I credit the paper for stating the disagreement (Strength 4), but stating it is not the same as
bounding its consequences. By the paper's own sign test the fourth displacement component improves
27 of 34 crystals, which is p ≈ 9×10⁻⁴, and the fourth modifier 29 of 34, p ≈ 7×10⁻⁵, each
positive in all six folds. "Below what that rule licenses" understates this: the rule does not
merely fail to stop, it rejects decisively. Meanwhile every downstream quantity — the 0.0075 Å
amplitude, the 0.28 cosine with refined models, the 43/31/26 length-scale shares, the
B70–B72 against B99–B106 contrast, the 0.160/0.167 radial alignment — is computed at K = 3, and
the paper reports no sensitivity to K. If the fourth component is real, some of these move.
Showing the four or five headline numbers at K = 2, 3, 4, 5 would cost little and would convert
a stated tension into a bounded one.

Relatedly, the Method lists three rank criteria and the paper reports only two. "Principal angles
between bases fitted on disjoint halves of the crystals" is named in Sec. 2 as a criterion and the
number never appears. That is the most direct evidence of subspace stability in the paper and its
absence is conspicuous — particularly since disjoint halves means two fits at n = 17 crystals on a
450-column warp space, where spiked-covariance theory (which the paper cites: Johnstone, Baik et al.)
predicts a badly tilted estimated subspace even when the spike is above threshold. The only
principal cosines given (0.98, 0.94, 0.91) are between the K = 3 and K = 8 *nested* subspaces of
the same fit, which is a much weaker statement.

**4. The "held-out crystal" claim is fair for the basis but not for the random-effect model, and
the paper's own table shows why. (Moderate.)**

App. C: "for a left-out crystal the nuisances are fitted on one half of its reflections and the
predictive likelihood evaluated on the other." Taking this at face value:

- *What is clean.* The shared basis V (and Ψ) is estimated without the crystal's fold, so the
  gain does test generalisation of the shared structure, and the matched-dimension randomised-field
  row rules out the obvious "extra parameters fitted on half the reflections" explanation. On the
  narrow question of whether the basis generalises across crystals, I think this is a fair test.
- *What is not a prediction.* The per-crystal coefficients a_n are obtained from the crystal's own
  first half (the text does not say whether a_n is fitted at the mode or marginalised under Ψ from
  a first-half posterior — this matters and should be stated). Either way, no number in the paper
  is a prior-predictive: nowhere is a crystal scored with a_n integrated out under Ψ alone. That is
  precisely the quantity the paper invokes to justify the random-effect version, which is
  "retained because it supplies the ensemble distribution against which new crystals are judged".
  The distribution is never used as one.
- *And Table 1 is consistent with the random-effect model contributing nothing measurable.* Fixed
  and random coefficients give +0.200 and +0.201 on held-out crystals and 33/34 either way — which
  is what you would expect when a_n is fitted from data in both cases, so the table cannot
  distinguish the two. The paper's framing ("predict equally well") is accurate; my objection is
  that this is presented as a benign tie when it is in fact the absence of evidence for the
  distributional claim.
- One further leak-adjacent point that I do not think is fatal but should be stated: the fit uses
  "each crystal's own automatic refinement for the rigid placement", so a held-out crystal's own
  refined model does enter its setup, while Fig. 3 then compares the fitted field with that same
  refined model. The paper defuses most of this by showing rigid motion and strain agree with the
  refined displacements at −0.00 and +0.03 against null SDs of 0.003 and 0.050, and by the c-edge
  removal test (0.25, 9.5 null SD). Say this explicitly where the 0.28 is first claimed, rather
  than leaving the reader to assemble it.

Finally, rank is selected by held-out likelihood on the two reflection partitions and the same
two partitions are what Table 1 reports. Two partitions reduce variance; they do not remove the
selection bias. A third partition touched once, at the end, would.

**5. Two quantities are reported under the same name at values that differ by 3–13×. (Moderate.)**

The comparator for "the plasticity sought is well below the spread of the refined models" is
0.0974 Å at the median in Sec. 1, and "a coordinate error of 0.030 Å for the individual models"
in Sec. 3.1. These are different estimands (mutual spread vs. per-model error), but they are used
for the same rhetorical purpose in the same argument, and their ratio is itself informative: if the
models' mutual spread (0.0974 Å) exceeds their own coordinate error (0.030 Å) threefold, the
excess is not obviously restraint-shaped noise, which is the paper's premise. Reconcile them.

More sharply, the amplitude and the cosine do not sit comfortably together. The refined
displacements project onto the field direction with magnitude ≈ 0.28 × 0.0974 ≈ 0.027 Å, roughly
3.6× the fitted field's own 0.0075 Å rms. The paper says "Amplitudes set the same bound", but the
discrepancy has the *wrong sign* for the paper's own shrinkage argument: App. D says restraints
shrink a real change by α/(α + w_r λ), so the restrained route should report a *smaller* amplitude
along a shared direction, not one 3.6× larger. Either the normalisations of the two numbers differ
(plausible — say which), or something beyond the field is moving the refined models along that
direction, which is a substantive point for the discussion. I flag that I am uncertain here: I
cannot tell from the text whether 0.0974 Å is per-atom rms from the reference or a pairwise spread,
and the factor depends on that.

**6. The per-reflection normality argument is stated wrongly. (Minor, but it is a statistics claim
in a statistics appendix.)**

App. E: "the largest single reflection carries 0.0002 of the total, so the sum over some 5400
reflections is normal to the accuracy of the Lindeberg condition". Two problems. The Lindeberg
condition is about the *variance* shares of the summands under a truncation, not the share of the
total; with skewness 1.61 and excess kurtosis 36.9 the two can differ considerably. And Lindeberg
is an asymptotic convergence statement, so "normal to the accuracy of the Lindeberg condition" is
not a quantity — the thing with an accuracy is a Berry–Esseen bound, ≈ C ρ₃ / (σ³√n), which the
authors have everything in hand to compute. Replace the sentence with the max variance share and a
Berry–Esseen number and the claim becomes checkable. The companion across-crystal result is handled
correctly: skewness 0.43, excess kurtosis −0.97, Shapiro–Wilk p = 0.037, therefore sign and rank
tests across crystals. That is the right response to a failed normality check and I have no
complaint about it.

**7. "367874 held-out contributions of the 34 crystals" does not look held out. (Minor.)**

367874 / 34 ≈ 10820 per crystal, which is the full reflection count ("about 10 000 reflections per
crystal"), whereas the held-out-crystal protocol scores half of each crystal (and App. E itself says
5410 for one crystal's partition; 34 × 5410 ≈ 184000, half of 367874). Also, Sec. 2 defines the
reflection hold-out as "a tenth of reflections" while App. C uses halves. Both protocols may well
be in use for different purposes, but then they need different names.

**8. On the nulls: right in kind, but one null is missing and one may be unmatched. (Moderate.)**

The nulls are better chosen than is usual — randomised fields matched in dimension and smoothness
(parameter count), crystal-label derangement (crystal specificity), circular shift along the chain
(along-chain smoothness), rotation of the anisotropy. Two gaps:

- *The null the paper's own thesis demands is absent.* The paper's case against refinement rests on
  a pipeline that manufactures a reproducible leading mode from data with nothing in it, shown in
  simulation. The corresponding test of *this* estimator — run the full EM on real Mac1 data with
  crystal identity destroyed (e.g. reflections reshuffled between crystals within resolution shells,
  or the nuisance-fitted residuals permuted), and show that no rank-3 structure appears — is not
  reported. Randomised *fields* control for the parameters the basis spends; they do not control
  for the estimator's propensity to find a low-rank basis. Given that this is the paper's central
  epistemic claim, running its own standard against itself on real data would be the most valuable
  addition, and I would expect it to pass.
- *The contact-direction null may be unmatched.* The fitted fields are orthogonalised against rigid
  motion and strain and weighted 43/31/26 across the 20 / 14.1 / 10 Å levels. Are the
  "random fields of the same smoothness" orthogonalised the same way and given the same level
  weighting? A coarse field that retains any residual rigid-like component will carry a net radial
  component against a neighbour on one side almost automatically, and the reported contrast
  (0.160 and 0.167 against 0.063) is not large. The amplitude-side contact claim is controlled for
  reference B (0.419 → 0.380); the direction-side claim is not controlled for anything comparable.
  Of all the results in the paper, this is the one I think a better-matched null could most
  plausibly eat, and it is load-bearing for the abstract's closing claim about "a molecule breathing
  against its own lattice". Note also that p = 0.004 is quoted "for both" fields with no multiplicity
  statement, and per Weakness 2 the two fields are not separately defined anyway.

**9. Production. (Note.)** The submitted PDF is compiled with `\drafttrue`, so all 328 `\chk{}`
values render in orange, and the macro's own comment reads "number taken from the series runs;
verify against the results files". A reviewer cannot tell which numbers the authors consider
verified. The body also runs to the full eight pages before references.

## Questions for the authors

1. **What baseline does Table 1's K = 0 use, and can you reconcile +0.200 per observation with
   Table 3's +0.0371 for all six fields plus the contrast, and with App. E's G = 0.02158?**
   This is my first question and the rest matter less if the answer changes the scale of the claims.
2. For a held-out crystal, is a_n fitted at its mode on the first half of reflections, or
   marginalised under Ψ from a first-half posterior? And what is the prior-predictive gain, with
   a_n integrated out under Ψ and nothing of the crystal's own coefficients fitted? That number is
   the one that would support keeping the random-effect model.
3. What are the principal angles between bases fitted on the disjoint halves of the crystals
   (the criterion named in Sec. 2 but never reported)? At n = 17 per half, how tilted do you expect
   the estimated subspace to be, given the spiked-covariance results you cite?
4. Does "each component is rescaled so that its coefficients match their prior" make the
   34 / 33 / 32 per cent split automatic? If so, what independent evidence for rank three do the
   fitted coefficients provide? And how do 34 / 33 / 32 and the per-field held-out gains
   +0.0116 / +0.0057 / +0.0027 describe the same spectrum?
5. Do the 0.0075 Å amplitude, the 0.28 cosine, the radial contact alignment and the
   B70–B72 / B99–B106 contrast hold at K = 2, 4 and 5?
6. Displacement and modifier coefficients are collinear at principal cosines 0.99, 0.99, 0.95, yet
   their held-out gains are nearly additive (+0.0199 and +0.0162 separately, +0.0352 jointly). Is
   the split between position and order identifiable, and does the claim that "displacement and
   disorder fall in different places" survive fitting each family alone?
7. Are the randomised smooth fields used for the contact-direction null orthogonalised against
   rigid motion and strain and matched to the fitted fields' 43 / 31 / 26 level weighting? If not,
   what does the comparison become when they are?
8. What happens if the whole EM is run on Mac1 data with crystal identity destroyed — does a
   rank-3 structure appear, and at what held-out gain?
9. How often does the per-crystal fit land in a different local optimum (Sec. 2 says it has
   several), how is the EM initialised, and how much does V move across initialisations? A
   single-mode Laplace approximation is harder to defend when the mode is not unique.
10. Was rank selected on the same two reflection partitions that Table 1 reports? Is a third,
    untouched partition available?
11. Is the median difference of −0.013 between random and fixed coefficients a median of paired
    per-crystal differences? It has the opposite sign to the difference of the reported medians
    (+0.201 − 0.200), and no spread is given.
12. Does "367874 held-out contributions" mean all reflections of all 34 crystals rather than the
    held-out halves?

## Score and confidence

**Score: 7 (accept — a good paper that the workshop would benefit from, conditional on the Table 1 /
Table 3 discrepancy being resolved).**

Reasoning against a higher score: an order-of-magnitude inconsistency between the headline table and
two appendix computations of the same quantity, and a set of per-component claims I do not believe
the estimator identifies. Reasoning against a lower score: the critique of restrained-refinement
model populations is demonstrated rather than asserted, on a simulation with a matched
nothing-moved arm; the held-out protocol is genuinely careful about the unit of analysis; the
randomised-field and derangement controls are the right ones; and the paper reports its failed
checks with a bound on their power. I did not penalise it for being short, for deferring the route
back to generative ensembles, or for the single-protein single-lattice scope, all of which the
limitations paragraph names.

**Confidence: 4 for the statistics and the evaluation protocol** — I read the derivations and
checked the arithmetic I could, and the Table 1 / Table 3 problem is a plain accounting
discrepancy rather than a matter of judgement. **Confidence 2 for the crystallographic machinery**
(the σ_A / bulk-solvent / intensity-likelihood layer, the PanDDA-derived reference model, and
whether 2.5 Å truncation costs anything here); I take those on trust and a reviewer with that
background should check them. **Overall confidence: 3.**

**Recommendation:** Accept — the modelling idea and, more importantly, the discipline of testing it
against arms where the answer should be nothing are exactly what this workshop should be
discussing, provided the authors reconcile Table 1 with Table 3 and either identify or withdraw the
per-component claims.
