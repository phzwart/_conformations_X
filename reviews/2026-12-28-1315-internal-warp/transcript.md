### 12:10 author
Asked to see what mathematics the repository holds and how the fit is done.
### 12:20 agent
Read `main` and both open review branches. Reported that one best warp per crystal is subtracted as if known, and that the shared modes come from those warps.
### before 13:15 author
"We need to write the warp and the stretch as internal coordinates to the protein, and then transport that out to the translation rotation bit, so that the fields we calculate make sense even with minor unit cell changes."
### before 13:15 author
Lattice strain "is not a thing. Everything is molecular based": strain inside the molecule causes the lattice to change.
### before 13:15 author
Wants the warp as a vector field that is a series, "so that we can see different components".
### before 13:15 author
Rejected normal modes of the protein. Wants an orthogonal basis "explicitly free from restraints"; moving averages across known atoms are acceptable.
### before 13:15 agent
Proposed the eigenvectors of a distance-only kernel over the atoms, with rigid motion projected out, and integrating the warp out of the likelihood.
### 13:15 author
"Okay, write this up in a note and push that into that repo."
### agent
Wrote `note.md` and `checks.py`. F1 to F3 discussed; the paper was not edited.
### after 13:15 author
Wants the warp as a series approximation with coefficients, so that it is not over-parameterised. Basis functions and coefficients are to be refined "independently, using crystal splits like we did in the past".
### after 13:15 author
Proposed landmarks, then "a Sobol set throughout my protein mask", placed in internal coordinates. The field has to hold up "against multiple random splits and multiple random instances of the Sobol points".
### after 13:15 author
On that spread: "I'm not sure if it's an uncertainty. It is a spread within whatever the data and the prior holds equal." Wants ambiguity and uncertainty told apart.
### after 13:15 author
Considered neural fields and chose a Gaussian process. Accepted one plain vector per point; the flow field "can only be done at a later stage".
### 13:32 author
Agreed to add the Sobol points and vectors to the note. Wants to discuss how the series is set up.
### agent
Rewrote sections 2 and 3, extended section 6, added check 7. The check corrects a statement made in the conversation: draws of the points agree as soon as the points are dense, also when the field is wrong (F4). The order displacement first, density later is a proposal, not decided.
### 13:32 to 14:04 author
Proposed deformation fields on the Sobol points with several length scales, 20 A divided by powers of root 2, "all orthogonal", so that no length has to be guessed.
### 13:32 to 14:04 author
Expects the objection that displacements near 0.01 A are noise. Distrusts the diffraction precision index and coordinate errors from half sets, since independent fits "suffer from coupled restraints".
### 13:32 to 14:04 author
Thesis: differences between independently refined structures can to a large part be "identifiability issues, shaped by the prior". For a machine-learning audience: training data for plasticity can be restraint-driven. Asked to pare the plan down to a single paper.
### 14:04 author
"We need to have difference density in from the start because that's the juicy bit", shown in a Fourier map. Wants to show that the largest systematic changes between structures are due to shifts, "tiny changes in lattice parameters and warps", and that this gives "an interpretable signal in terms of structural plasticity".
### agent
Recorded both decisions and compared the claim with the numbers on the warp-theory branch (F5). Corrected two statements made in the conversation: the 34 Mac1 crystals carry no fragment, and half sets of one crystal's reflections do not reveal systematic errors.
