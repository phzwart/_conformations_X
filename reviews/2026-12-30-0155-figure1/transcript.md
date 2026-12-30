### 01:05 author
Asked why the warp field reports a leading component where nothing moved.

### 01:10 agent
Showed it is the fit's own covariance read back: the leading null direction matches the softest
eigenvector of the inverted matrix at cos 0.996. Whitening by that covariance removes it.

### 01:16 author
"the figure needs to be reordered so that it make logical sense. i think c should be b. in b i
also think we need the difference map of the non-motion. no need to show true. make sure that the
molecules are all on same scale and that the central atoms are same horizontally"

### 01:30 agent
Rebuilt Figure 1 as a, coordinates, maps, warp field, every panel from one simulation on one seed,
all molecules at 88 px per Angstrom with the carbons aligned.

### 01:40 author
Asked whether the motion can be read off the difference maps, "like a maximal gradient direction".

### 01:45 agent
Implemented the gradient over curvature shift. It failed its noise-free control, which exposed a
Fourier phase-sign error in the scratch toy module used this session. The repository's own
synth_maps is correct and the published figure is unaffected. With the sign right the estimator
passes its control at cos 0.979 and recovers the planted motion at cos 0.973.

### 01:41 author
"if we have two components called, can we rotate components such that they look like what we
expect them to be?" and "the components can be 'mixed' we should unmix them"

### 01:42 agent
Noted the subspace is identifiable and the rotation inside it is not; ICA needs non-Gaussian
amplitudes, which this toy lacks by construction. Target rotation with a retained-fraction readout
left as an open item.

### 01:48 author
"can we put a p value on the found eigenvalue of the component instead of 'called' we don't need
the cos values either that can go in the text / caption"

### 01:49 agent
Replaced the counts with Monte-Carlo p-values, 5000 simulations each.

### 01:52 author
"warp field is ok" as the name for the fitted field.

### 01:53 author
"make it so"
