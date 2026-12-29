### 28 Dec 22:29 author
Asked whether the native DMSO work gives a complete story for the outline, and whether R and R free can be quoted per crystal.
### 22:31 author
"I don't want to individually refine things." Use refined models from PDB-REDO, Zenodo or wherever they are.
### agent
Fetched the 34 deposited refined models; tabulated R values and the common free set.
### 22:58 author
"Can you build a warp field or get a warp estimate"
### agent
Derived the warp from the coordinates and compared it with the fit to intensities, free reflections left out (F1, F6).
### 23:31 author
"We need to show that we can reduce free LLG"
### 23:32 author
"we didn't refine anything. We only fit a first order perturbation"
### agent
Scored the free log-likelihood by layer with random controls on 34 crystals. Corrected the wording to first-order fit.
### 29 Dec 01:07 author
Leave out the two problematic crystals. Refine the structure against all data in macrocycles, "first coordinates then B values then the rest, all fields", with phridge.
### 01:41 author
"We need to use the intensity target of course"
### agent
A closed-form amplitude target had been put in after wrong likelihood values. The cause was a mistake in the agent's call, which read one reflection only; the integral of phridge agrees with brute force to 5e-6. Refined on the intensity target (F5), refitted the fields and scored again (F2, F3, F4). The fields were not fed back into the coordinates.
### 06:30 author
"Make sure code models and results are in repo"
### agent
Put code, models and results in this folder. The paper was not edited.
