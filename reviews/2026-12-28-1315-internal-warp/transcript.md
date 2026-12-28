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
