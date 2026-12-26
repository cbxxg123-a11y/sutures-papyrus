# A geometric prior for one missing fibre span

## Construction

Take two visible tips $a,b$, define $\ell=\|b-a\|$, $e=(b-a)/\ell$, and let $L(u)=a+u(b-a)$. The 33 parameters are $u=0,1/32,\ldots,1$. No estimate uses the true length of the missing arc.

**Information from the ends.** On either stub, follow the polyline away from the gap by $h$ voxels, clamping at the last visible vertex. The unit secants $p_h,q_h$ are both oriented in the direction of travel from $a$ toward $b$. The cubic Hermite offset from a straight chord is

$$
H_h(u)=\ell\{u(1-u)^2(p_h-e)-u^2(1-u)(q_h-e)\}.
$$

Take $h=12,24,48$. A single cubic uses $L+H_{12}$. The tuned endpoint-only predictor uses all three offsets.

**Information from neighbours.** Query a KD tree for a vertex within 86 voxels of the chord midpoint. Exclude the target fibre or both input trees. A candidate reference must span the two planes through the tips with normal $e$. Orient it for increasing endpoint projection. Reject a non-increasing sampled segment within the selected bracket. Intersect it with planes along the chord by linear interpolation to get $r_j(u)$. Its bend is

$$
B_j(u)=r_j(u)-(1-u)r_j(0)-ur_j(1).
$$

For $d_0=r_j(0)-a$ and $d_1=r_j(1)-b$, define $D^2=(\|d_0\|^2+\|d_1\|^2)/2$ and $S=\|d_1-d_0\|$. Reject $D>70$. Let $v_m$ be the eight unit secants between every fourth sample. Set $A=\operatorname{mean}_m(e^\top v_m)^2$. This is a sign-invariant alignment measure. Reversing a fibre does not change it. The raw weight is

$$
w_j=A^2\exp[-(D^2/32^2+S^2/(0.15\ell+6)^2)/2].
$$

Use $B=\sum w_j^2 B_j/\max(\sum w_j^2,10^{-12})$ and $t=\min(1,\sum w_j/0.8)$. The weight sum describes the available geometry. It does not estimate the probability that any two fibres share a sheet.

**Mixing rule.** Each row is a coefficient vector on $(H_{12},H_{24},H_{48},B)$. Interpolate each coefficient linearly in the observed tip distance. Clamp outside the anchor range.

|tip distance|tuned ends E|neighbours only|combined C|
|---:|---|---|---|
|48|0.67, 0, −0.08, 0|0, 0, 0, 0.65|0.60, −0.02, −0.15, 0.37|
|96|0.75, −0.24, −0.11, 0|0, 0, 0, 0.84|0.56, −0.21, −0.20, 0.69|
|144|0.52, −0.31, 0.12, 0|0, 0, 0, 0.91|0.30, −0.14, −0.19, 0.87|

The joint proposal is $L+(1-t)E+tC$, with E and C denoting the offsets formed from the corresponding coefficients. They vanish at both tips. The weights and length scales are engineering choices. We explored different powers, robust averages and local linear fits on s1a and used rounded values informed by least squares on those masks. There is no unique physical law selecting these numbers. The s1a rows are development results.

## Evaluation

Use published hand-traced paths. Collapse consecutive duplicate locations. For each nominal gap $g$, require at least eight vertices and path length at least $g+72$. The cut vertices are the nearest in cumulative arc length to midpoint ± $g/2$. Require two additional vertices on each visible side, at least two interior vertices and at least one voxel of endpoint separation. The hidden arc is used for choosing the task and measuring the prediction. Snap-to-node means the realised length varies. For the lower-density 96 control, a fixed permutation partitions each cube in two. All trees in the target half are excluded. Both controls and proposals see the same tips and stubs.

Resample each prediction and hidden path independently by arc length. The primary score is the mean of the 31 interior Euclidean distances, averaged within cube, then within scroll and finally equally over the two scrolls. Report the relative drop of these means. The maximum is over the same sampled grid. Tables average cube-specific 95th percentiles and sum counts over paths. The different gap sizes overlap, so do not add their sample counts to infer independence.

The development scroll is s1a. The two evaluation scrolls are s3 and s5. The protocol file was written before downloading those two groups. It records the frozen implementation, primary decision and secondary slices locally. There is no claim of independent registration. The additional closest-point and rounding checks, case displays and integration tests were added later. They do not feed back into the reported estimator.

## Reproduce in a fresh directory

Use a clean copy with line endings preserved. The checksum test covers bytes. The source archive includes a Git attributes file to retain LF. No external service is needed after acquiring dependencies and the 31 annotation files, about 136 MB in total. Use the project root as the working directory. The optional plots use Matplotlib.

~~~sh
python -m pip install -r requirements.txt
python -m unittest test_gap
python fetch.py s1a
python fetch.py s3
python fetch.py s5
python benchmark.py s1a
python benchmark.py s3
python benchmark.py s5
python report.py
python check_distance.py
python roundtrip.py
python figures.py
python extremes.py
~~~

The checksum list fixes each NML input. Source and output hashes are checked before resuming. The integration test splits a real path from each scroll in a temporary copy, removes the hidden nodes, and compares the output CSV byte for byte against the masked run. It also reads and checks the rounded NML coordinates. No live WEBKNOSSOS instance is needed to run that test. Display or editing inside a live annotation platform has not been validated.

For a library call, pass two arrays of shape (number of vertices, 3), each starting at the gap and travelling outwards on visible data. The reference dictionary maps integer tree IDs to other polylines.

~~~python
from curves import generate
from span import Neighbors
curves, supports = generate(left_stub, right_stub, Neighbors(other_paths))
proposal = curves["joint"]
~~~

This workflow addresses a known gap inside a regional annotation. It cannot infer that unknown pairings belong together. Priors from nearby well-traced fibres can be harmful in a different bundle. No CT intensities, winding constraints, learned segmentations or outcomes of human review are used. The controls here are interpolation methods, not end-to-end automatic tracers.
