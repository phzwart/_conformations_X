### 21:02 author
Conversation before the session, on the cyclophilin A series. Asked whether the difference map can be rotated and translated back to a common frame: "we need a local-frame perturbative descriptor to not be swamped by local shift changes".
### 21:53 author
Interested in local probabilistic PCA frames around residues, "in a sliding-stiched window approach". Asked how it looks mathematically (21:58).
### 22:01 author
"perhaps we need a global pPCA + deformation / warping on top?"
### 22:30 agent
Tried the construction on six wild-type crystals and reported the outcome in the conversation. None of those numbers is in the paper.
### 22:34 author
"Write up the theory first into the appendix of the paper".
### 22:36 agent
Started from `main`. Checked nine statements numerically (`checks.py` in this folder) and verified the new references.
### 22:39 agent
Added the appendix. Commit f1bea5e (F1). Changed the model to density carried by the displacement. Recorded F2 and F3, not edited.
### agent, last step
Moved the new references up in the file so that this branch merges with the open review branch of 23 December (F1).
### 22:43 author
Agreed to the joint fit and the mutants.
### 23:11 author
"Can we do a ppca series with these movement modes and warps?"
### 23:17 author
"The movement stretch and warp should be a series as well, so that we have both components when we have a load of crystals".
### 23:18 author
Noted that this also takes up cell differences and changes in sampling reciprocal space.
### 23:44 author
Asked whether rotations share a fixed point, and for a picture of how the fields change the structure.
### 23:52 author
"Finish the analyses and add it to the notes / supplement for the paper. This is all valuable info and we need it to incorporate this into the outline we have to draft".
### 01:34 agent
Added the two-series theory (b4f4db6, F4), the cyclophilin A appendix (9cc0e3e, F5) and the text on the joint fit (cef65b8, F3). Recorded F6, not edited.
### 05:46 author
Noted that the mutant scan is seen from a difference map as well, and prefers to show this on native data first.
### 05:48 author
"if we can show collective motion that is plausible thats ok"
### agent
Compared the native modes with normal modes and with ten other crystals, made ordinary difference maps, and found the Cys52 site. Commit 9660a18 (F7).
### 06:31 author
"The goal here is to get to collective motion and explaining data across multiple crystals"
### 06:40 author
Asked whether the intensity target is used throughout. Some scores used a quadratic approximation; they were redone with the full likelihood.
### 06:42 author
"What we did now needs to be squared away with the 4 atom example as well."
### 07:15 author
Agreed to three steps: estimate crystal errors properly and refit; put the two-part series into the four-atom example; rewrite Method, appendix and outline around shared motion.
### 08:50 agent
Done as F8, F9, F10, F6, F2. Found that the crystals resemble each other beyond movement, with no place in the molecule; source open.
### 10:31 author
"for the 4 atom case, we had a clean case individual refinement looks like motion,. what happened"
### agent
The occupancy test had pushed the clean comparison aside. Passage, figure and Discussion changed; agreed at 10:32.
### 10:30 author
Agreed to run Mac1 with the movement part of the series.
### 10:32 author
Agreed to restore the four-atom comparison, then carry on with Mac1.
### 13:36 agent
Mac1 done as F11 to F13. Two shared modes predict all 34 crystals left out; density and movement follow the same crystal directions; both are present by simulation. A first run placed the model in each recorded cell and was repeated from fractional coordinates, because the stretch undid the recorded differences along a and b.
