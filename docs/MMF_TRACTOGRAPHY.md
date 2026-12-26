# Moving frames tractography (`algorithm: mmf`)

`nim_tractography_mmf` follows a fibre as a curve that carries its own
orthonormal frame. Where the streamline trackers integrate the direction field
`dx/ds = v(x)` and re-read `v` from the data at every stage, the moving-frames
tracker advances the whole frame `E = (e1; e2; e3)` with the **connection
1-forms** of the data's frame field, evaluated on the direction of travel, and
the position with the first frame vector:

```
dx/ds = e1,        dE/ds = Omega E,        Omega_ij = w_ij(e1) = sum_k wij_k e1_k.
```

Omega is skew-symmetric with the two curvature components `w_12(e1)`,
`w_13(e1)` and the twist `w_23(e1)`. One step is the closed-form exponential of
this motion (a rotation of the frame together with a circular arc of the
position, by the Rodrigues formulas), so the frame stays exactly orthonormal
without re-orthogonalisation and the step is **exact for a planar arc of
constant curvature, at any step size**. Higher order comes from Lie group
integrators built around that step: Lie–Euler, the exponential midpoint rule and
the commutator-free fourth-order method CF4 (`integrator.method: euler | rk2 |
rk4`). On a fibre with torsion the tracker drops the twist (it is not a datum of
DTI, see below), so there Omega is not constant along the fibre in the carried
frame and the step is exact only to the order of the integrator. The scheme
itself is `advanceFrame.m`, shared with the moving-frames test suite (the
`Moving Frame Tractography/matlab` folder), whose notes
`doc/MMFtractography_notes.tex` give the mathematics, the gauge, the variants and
the verification on analytic fields in two and three dimensions. This page
covers only what connects the scheme to the voxel data of a nim.

## The frame field and its connection, from the voxels

The DTI principal eigenvector is a **line** field: the sign the eigensolver
writes for each voxel is arbitrary. The direction between voxels is therefore
read from the interpolated dyadic `v1 v1'`, which is sign-invariant — the same
six interpolants, kernel (`interpolation.method`) and `upsample` as the hinec
tracker — and the data's frame at a point `x` is

```
e1(x)   = principal axis of D(x) = interp(v1 v1')
e2, e3  = a completion of e1 (reference-axis projection)
w_1j,k  = e_j . d e1 / dx_k      j = 2, 3     (the curvature components)
w_23,k  = 0                                    (the twist is not a datum of DTI)
```

By default (`mmf.connection: nodal`) the connection is computed at the voxel nodes
from the nodal `v1`, by fourth-order differences of the dyadic, and interpolated
between them with the kernel. With `mmf.connection: derivative`, `d e1/dx_k` is a
sign-aligned central difference of `e1` of the *interpolated*
field (`mmf.gradient_delta` voxels), so the connection is that of the field the
streamline trackers integrate. With the spline kernel that field is C2 and the
connection continuous; with the cubic and trilinear kernels the derivative of
the field jumps at the voxel faces, the connection is discontinuous there, and
the step — exact only for a connection that is constant along the arc — is
then as accurate as any integrator on a kinked right-hand side (see the
numbers below). `config/mmf_dti_march.yml` therefore uses the spline kernel. The
scheme runs with `'Twist' 'zero'` (a rotation-minimizing normal plane), so the
arbitrary completion `e2, e3` never enters the position: a step uses only the
curvature vector `(e1 . grad) e1` of the field, expressed in the carried frame
through the gauge `G = E Et'` that `advanceFrame` computes at every evaluation.
That gauge is also what absorbs the sign flips of the axial data — the "flip if
the dot product is negative" of streamline tracking, extended to the whole
frame.

## Modes (`mmf.mode`)

| mode | what the carried frame is | when |
|---|---|---|
| `transport` | carried by the connection only; the data enter through the curvature and the gauge | the frame scheme proper; the heading, once in error, is never corrected |
| `reanchor` | replaced by the data frame after every step (signs chosen by the transported frame) | the closest relative of streamline tracking, with an arc instead of a chord; the direction cannot drift from the data |
| `adaptive` (default) | transported, re-anchored only after a step at whose end the carried `e1` has drifted from the data's `e1` by `mmf.reanchor_tol` radians or more | trusts the transported heading while it agrees with the data and snaps it back where it does not |

The drift at every point and the re-anchoring decisions are recorded
(`meta.mmf.reanchored_fraction`; per step in `meta.trace` with `debug.trace`).
The default tolerance is `0.2` rad, the one of MMF-4s (see [the
scores](#on-data) for what it does on data).

## Termination

The connection is returned non-finite wherever a point is outside the volume,
outside the propagation mask (or the brain mask), below the FA floor
`termination.fa_min` or without a well-conditioned principal axis.

**Since 2026-11-16 a non-finite connection does not stop a tract.** `advanceFrame`
takes it as zero at that stage of the step and takes the step (line 945 of
`advanceFrame.m`, `maxRot(bad) = NaN;`, is switched off, so that the file is the
moving-frames test suite's). A tract that leaves the mask, drops below the FA floor
or meets a point without a principal axis runs on **straight** along its carried
`e1`, through non-tissue, until it re-enters tissue (where the data's axis is read
again, and the adaptive mode re-anchors onto whatever bundle it meets), leaves the
volume (`outside`) or reaches `max_arc`. The tracker drops only a last node that
lies outside tissue, so tracks contain these straight runs outside the brain.
`fa`, `outside_mask` and `outside_domain` no longer occur as stop reasons. With
`angle_max: 0` (the preset of MMF-4s) nothing limits the heading at
re-entry. Before, `advanceFrame` stopped a tract **before** a step at whose stages
the connection was not finite, and every node of a track was an integration node
inside tissue; reverting the commit that switched the line off (the line, the
tests and these notes) restores it. `advanceFrame.m`'s own help still describes the
`nan` stop, as the suite's copy does. Leaving the volume stops the tract, and the
cut boundary point is dropped.

**Since 2026-11-27 the mask stops a tract again** (`mmf.mask_stop`, default `true`):
each half-track ends at its last node inside the propagation mask (or the brain
mask), termination `outside_mask`. The tracking is causal, so this is the start of
the track that runs on without the key, and the straight runs (or coasts) outside
the brain are gone; inside the mask points without an axis are still no stop (the
FA floor: next paragraph). `mask_stop: false` restores the tracker of 2026-11-16 to 2026-11-26,
whose tracts ended at the face of the volume (ISMRM 2015 on 2026-11-26: MMF-4a F1 0,
99.9 % of its half-tracks leaving the volume).

**Since 2026-12-01 the FA floor stops a tract again** (`mmf.fa_stop`, default `true`):
each half-track ends at its last node before the first one whose interpolated FA is
below `termination.fa_min` (or not finite), termination `fa`. That is where
`algorithm: hinec` stops, and where this tracker stopped until 2026-11-16. It is the
same cut of the finished half-track as the mask stop, and the tract a stop there
would give for the same reason. From 2026-11-16 to 2026-11-30 a tract crossed such
stretches inside the mask (straight, or on its buffer with `mmf.hold`) and went on in
whatever tissue lay beyond. On ISMRM 2015 (2026-12-01, `termination.fa_min` 0.08)
80 to 84 % of the half-tracks reached a node below the floor and 35 to 56 % of the
arc lay beyond it: on the same seeds F1 was 0.25 to 0.32, against 0.46 to 0.48 for
the same tracts cut at the floor and 0.41 to 0.42 for `algorithm: hinec`. Crossing
only short stretches (back above the floor within 1, 2 or 4 voxels) scored lower
than the plain stop, the more the longer the stretch. `fa_stop: false` restores the
tracker of 2026-11-27 to 2026-11-30. A point without an axis is still no stop.

The angle limit `termination.angle_max` (degrees per voxel of arc, through
`nim_angle_limit`: `min(angle_max * h, 90)` degrees per step, none for
`angle_max <= 0`) becomes `advanceFrame`'s `MaxTurn`. It bounds two turns: the
rotation `h |kappa|` of a step, evaluated at every stage, and the turn of the
heading as the data see it — the data's `e1` at the end of a step against the
heading at its start (modulo sign), in every mode. In the `reanchor` and
`adaptive` modes that is the turn a re-anchoring would realise, the
moving-frames counterpart of the angle between consecutive directions that the
streamline trackers test, which could otherwise put a kink of up to 90 degrees
into a track where the data's direction changes abruptly (a crossing seen in
DTI, an interface between bundles); in `transport` mode, which never
re-anchors, it stops a tract whose heading the data contradict beyond what
`angle_max` allows instead of letting it run through them. Where the interpolated
principal axis is piecewise constant with a swap plane, as across such an
interface, the connection is zero except within `gradient_delta` of the plane
and a step whose stages straddle it sees no curvature at all; this second test
is what stops the tract there. Unlike the streamline trackers, whose sign-aligned turn cannot
exceed 90 degrees, the 90 degree ceiling of `nim_angle_limit` is a real cap
here. Note also that the curvature of the interpolated principal-axis field is
large wherever the dyadic is nearly degenerate (crossings, planar regions:
the derivative of the principal axis grows like `1/(lambda_1 - lambda_2)`), so
`angle_max` stops more half-tracks in such regions than the node-to-node angle
test of the streamline trackers does. `termination.max_arc` is `advanceFrame`'s
`smax`.

The reasons are counted over the half-tracks of the seeds that were tracked in
`meta.termination` (`max_arc`, `angle`, `fa`, `outside_mask`, `outside`,
`outside_domain`, `no_direction`, and with `mmf.hold` `coast`, `exit` and `focus`,
see below; since 2026-11-16 `outside_domain` does not occur, `outside_mask` occurs
only with `mmf.mask_stop`, the default since 2026-11-27, and `fa` only with
`mmf.fa_stop`, the default since 2026-12-01, see above). Seeds outside tissue or without a
direction are not tracked and are counted by reason in
`meta.mmf.seeds_skipped`, and so, with `mmf.hold` and `mmf.seed_trusted: true` (the
default; `false` on 2026-11-25 only), are the seeds in the zone of the scheme
(`zone`, see below). ACT masks are
not used by this tracker.

With `debug.trace` the per-step records of the traced seeds have the layout of
the hinec tracker's (`pos`, `dir` = the carried `e1`, `fa`, `h`, `chord`,
`turn` in degrees, `flip` always false, `n_steps`, `termination`), so
`nim_track_diagnose` reads them, plus `drift` (angle to the data's `e1`),
`reanchored`, `kappa`, `s`, `coasted` and `confidence`.

## Degenerate data: MMF-4s (`mmf.hold`)

In a voxel where two bundles cross, the single tensor is a pancake and its
principal axis means nothing. A tract that reads the connection there turns into
the other bundle or, more often, stops on `angle_max`. The hold scheme of
`advanceFrame` lets it cross instead: inside a zone of degenerate data it does not
read the data at all but **coasts**.

With `mmf.hold: march`, the default, this is **MMF-4s**: in the zone the tract follows
the curvature and the fan-out of its last `hold_k` trusted nodes, marched by the
flatness of the connection. That is exact on circles, logarithmic spirals and rays, and
turns the curvature by the torsion on a helix. With it comes `reanchor_tol: 0.2`: a
config that only selects `algorithm: mmf` runs MMF-4s, with whatever `angle_max` it has
(the schema default is 225). The preset `config/mmf_dti_march.yml` sets
`angle_max: 0` (see [below](#angle-max) why); see [the scores](#on-data) below.
(`mmf.hold` also accepts `none`, no coasting, and `hold`, the connection held constant
along the coast. They are not presented here.)

**The definitions of 2026-12-04, with the zone of 2026-12-09.** The zone of MMF-4s is
the combined zone (`confidence: cl_csd`, [below](#cl-csd)): a point is untrusted only
where the tensor CL is below `hold_min` 0.2 and the CSD has two or more peaks
(`peak_ratio` 0.5). Its buffer holds 18 trusted nodes (`hold_k` 18), and a tract coming
out of the zone is re-anchored only where the tensor axis lies within 0.6 rad of its
heading (`agree_tol` 0.6, [below](#agree)). These are the schema defaults (`hold_k` 18
and `agree_tol` 0.6 since 2026-12-04, 3 and `Inf` until then; `confidence` `cl_csd` and
`peak_ratio` 0.5 since 2026-12-09, `cl` and 0 until then), so `algorithm: mmf` alone
and `config/mmf_dti_march.yml` run MMF-4s. MMF-4s reads the CSD peaks for its zone and
for nothing else: every direction and every connection of its tracts comes from the
tensor, and on a dataset without the CSD its zone is that of the tensor CL alone. From
2026-12-04 to 2026-12-09 its zone was that of the tensor CL on every dataset
(`confidence: cl`); the scores of those days below were measured with it. **MMF-4c**
takes its zone from the CSD peaks alone (`confidence: csd_peaks`) and follows them in
the crossings (`follow: csd_peaks`, [below](#follow)): `config/mmf_dti_mmf4c.yml` on
brain data, `config/fibercup_mmf4c.yml` on the FiberCup phantom, where MMF-4s is
`config/fibercup_mmf4s.yml`. `advanceFrame` keeps its own defaults (`'HoldK'` 3,
`'AgreeTol'` `Inf`), and the fixtures of the tests of the tracker pin those two values
and the confidence `cl`.

The tensor confidence (`mmf.confidence: cl`, and the tensor's half of `cl_csd`) is the
linear shape `CL = (l1 - l2)/l1` of the voxel
tensors (`nim.eval`), interpolated linearly and eroded by `hold_guard` voxels (the
minimum over the point and 14 points at that distance); a point is in the zone
where it is below `hold_min`. For a single bundle of eigenvalues 1.7, 0.3, 0.3
(CL 0.82) the default 0.2 is an equal crossing of about 80 degrees, 0.4 one of
about 70. But CL also falls with the anisotropy of the data, so **the floor belongs
to the dataset**: 0.15 and 0.2 were the best of the floors scored on the phantom,
and on a dataset of lower anisotropy 0.2 can be the tissue itself rather than its
crossings. The tracker reports the share of the tissue voxels below the floor, before
the erosion (`meta.mmf.zone_fraction`, and on the console), and warns above 40%
(`mmf:holdZone`). A voxel without a fit, outside the mask or below the FA floor is
no data: CL is interpolated over the voxels of tissue alone and the erosion reads
nothing else, so neither the edge of the mask nor the FA floor is a zone.

**The confidence from the number of CSD peaks** (`mmf.confidence: csd_peaks`,
2026-11-27; the zone of MMF-4c, and the CSD's half of `cl_csd`). On FiberCup (3 mm, b 1500, median FA about
0.15) CL does not single out the X crossing: its median is 0.18 inside the X and
0.15 in the rest of the phantom, so no `hold_min` makes the zone the crossing. With
`csd_peaks` the confidence is 1 in a voxel with one CSD peak, 0 in a voxel with two
or more and NaN in a voxel with none, interpolated and eroded as CL is; a peak counts
only when its weight is at least `mmf.peak_ratio` times the largest of the voxel (0.5
by default since 2026-12-09, the ratio of every test of this zone since 2026-12-02; 0,
the default until then, counts every peak CSD kept, `tractography.csd.peak_thresh` and
`max_peaks`). `nim_field` provisions the peaks (the same cached sidecar as
`field: csd`) while the tracked field stays dti. The confidence takes the values 0
and 1 at the voxels, so any `hold_min` in (0, 1] gives the same zone at the voxels
(the interpolation between them still depends on it).

<a id="cl-csd"></a>
**The combined zone** (`mmf.confidence: cl_csd`, 2026-12-09; the default, and the zone
of MMF-4s). A point is in the zone only where it is in the zone of `cl` and in the zone
of `csd_peaks`: the tensor CL is below `hold_min` there and the CSD has two or more
peaks that count. Each of the two confidences is read exactly as when it is the only
one, interpolated and eroded on its own, and the confidence of the point is the larger
of the two. So the zone of the voxels is the intersection of the two voxel zones, and a
seed is tracked when `cl` or `csd_peaks` would track it. CL alone marks single bundles
of low anisotropy as well as crossings, and the CSD peaks alone mark some voxels whose
tensor is still linear; the overlap keeps the voxels on which the two agree.
`nim_field` provisions the peaks as for `csd_peaks` (fitted with `tractography.csd.*`
and cached beside the dataset), and the tracked field stays dti: the CSD says where the
tensor is not trusted, and the tract never follows a peak (that is `mmf.follow`, MMF-4c).

**Without the CSD the zone is that of CL** (2026-12-09). In a tissue voxel without a
CSD peak CL decides. For a dataset without CSD peaks at all, `nim_field` says why none
could be provisioned (no diffusion signal to fit, for instance) and goes on, and the
tracker takes `confidence: cl`, warns (`mmf:noCsd`) and records it:
`meta.mmf.confidence` is then `cl` and `meta.mmf.confidence_asked` `cl_csd`. A run
through the tracker alone on a dataset that carries no `nim.npeaks` and `nim.peak_w`
does the same. A peaks file that is named (`tractography.csd.peaks_file`) and missing
or invalid is still an error, and so is `confidence: csd_peaks` without peaks.

The zone of the voxels also enters the field that the trusted nodes read: the axis of
the voxels of the zone is replaced by that of the trusted voxels around them before the
kernel interpolates it, and the spline kernel is global. Two runs that differ only in
their zone therefore differ slightly in every tract from its first step (on FiberCup a
median of 3e-4 rad in the first step between the CSD-peak zone and the combined zone),
not only in the tracts that meet the zone. The scores of the combined zone on FiberCup
are in ["The combined zone of MMF-4s"](#fibercup-clcsd) below.

<a id="cp-zone"></a>
**The zone from the planar shape of the tensor** (`mmf.confidence: cp`, 2026-12-16; a
trial, off by default). Two bundles that cross in a voxel give a tensor shaped like a
pancake: the two largest eigenvalues are close and the third is small. The planar
coefficient of Westin, CP = (lambda_2 - lambda_3)/lambda_1, measures exactly that, where
CL = (lambda_1 - lambda_2)/lambda_1 is low for a pancake and for a single bundle of low
anisotropy alike. With `cp` the confidence is 0 in a tissue voxel whose CP is above
`mmf.cp_thresh` (default 0.04) and 1 elsewhere, interpolated and eroded as the others
are, so the zone of the voxels is "CP above the threshold" for any `hold_min` in (0, 1].
The zone reads no CSD. MMF-4s still starts its zone seeds on the CSD peaks and pulls its
coast toward them (`seed_highest_peak`, `coast_pull`), so `nim_field` provisions the
peaks for those where either is on; for a dataset whose peaks cannot be had it says why
and goes on, and the tracker then tracks the seeds in trusted data only, without the pull
(warnings `mmf:noCsdSeeds`, `mmf:noCsdPull`). The zones on FiberCup are in
["A zone with fewer false alarms"](#zone-cp-cluster) below.

**Cleaning the zone by cluster size** (`mmf.zone_min_cluster`, 2026-12-16; a trial, off
by default, with any confidence). The zone voxels are split into clusters of face
neighbours, within each plane with `tractography.planar`, and a cluster of fewer than
`zone_min_cluster` voxels is made trusted (its confidence is set to 1 before the
interpolation). A real crossing is a solid block of voxels; a zone voxel on its own along
a single bundle is noise, and without it the tract no longer starts a coast there.
`meta.mmf.zone_cleaned_voxels` gives the number of voxels made trusted and
`meta.mmf.zone_fraction` the zone after the cleaning. 0 = off.

**A given confidence map** (`mmf.confidence: map`, 2026-11-27): the confidence is read
from `mmf.confidence_file`, a NIfTI or MAT volume on the dataset grid, and used as CL
is. It serves oracle tests: on FiberCup a map built from the published ground-truth
bundles (Théberge et al. 2021), 0 where two bundles cross at more than 30 degrees and
1 elsewhere, makes the zone exactly the crossings.

**Tracking in a plane** (`tractography.planar`, 2026-12-01; step 2, every algorithm with
`field: dti`). For a flat phantom, `planar: xy` removes the through-plane component of
the principal eigenvector of every voxel before tracking and brings it back to unit
length (`nim_field`). Then `e1` lies in the plane everywhere, so does its derivative
along the tract (the curvature), and a tract keeps the height of its seed while it
reads the data. A coast needs one thing more. The march (below) carries the held
curvature with the transverse block `B_pq = e_p . d e1/d e_q`, and with `e_2` the
normal and `e_3` in the plane its entry `B_32 = e_3 . d e1/d(normal)`, the change of the
in-plane direction from slice to slice (voxel noise in a phantom), turns an in-plane
curvature out of the plane: `Omega_12 = -(s - s_0) B_32 a_3 / u`. With a plane the
tracker therefore leaves the derivative along the normal out of its connection. `B`
then has no row or column across the plane, the marched curvature is
`a_3 / (1 + (s - s_0) B_33)`, the planar march of the suite at the height of the tract,
and the tract keeps the height of its seed in a coast as well. On curved fibres turned
by 10 degrees per slice with an untrusted band across them (`tests/unit/TestPlanarField.m`)
MMF-4s changed its height by up to a quarter of a voxel before this and by nothing
after it, and in the FiberCup runs of 2026-12-01 without it 5 to 13 % of the tracts of
MMF-4s still moved by more than half a voxel in height and 1 to 3 % of its half-tracks
still ended at the top or bottom of the tissue. The in-plane
direction of each voxel, the eigenvalues, FA and the confidence are unchanged.
`config/fibercup.yml` sets it: the phantom is three slices of tissue between two empty
ones, the tensor axis tilts out of the plane by a median of 4 degrees (noise, at random
from voxel to voxel), and without the plane 30 to 46 % of the tracts of this tracker and
24 % of those of `algorithm: hinec` left the tissue through its top or bottom before
they reached an end region (runs of 2026-11-27/30). Not for brain data.

**Leaving it.** In the `adaptive` and `reanchor` modes, a tract reaching a trusted
node is always re-anchored on the data, whatever its heading. The exit test of
`exit_tol`, which stopped a tract whose heading was more than `exit_tol` off the data
there (`exit`, the coast having left the bundle), is obsolete since 2026-11-23: the
key is still read, so that existing configs load, but ignored whatever its value
(the tracker warns, `mmf:obsoleteExitTol`, when it is finite), and `exit` no longer
occurs. The rest of this paragraph keeps the history of the test. Since 2026-11-24
non-tissue (outside the mask, below the FA floor) counts as the zone: a coast that
leaves the zone into non-tissue goes on coasting through it (its steps count
towards `coast_max`), and the tract is re-anchored where it reaches trusted
tissue; only `angle_max` limits that snap, nothing with the preset's
`angle_max: 0`. (From 2026-11-16 until then such a coast was not re-anchored in
non-tissue, ran on straight there, and its `coast_max` count restarted.)
Since 2026-11-17 `exit_tol` and
`coast_max` are `Inf` by default: no exit test, a tract leaving the zone is always
re-anchored, and no cap of the coast. The scores below were measured with
`exit_tol: 0.5` and `coast_max: 12`, the defaults until then, and were not measured
again; `coast_max: 12` can still be set, but since 2026-11-23 no setting gives the
exit test of `exit_tol: 0.5` back. The heading test of
`angle_max` comes first: data at the end of the step further from the heading
at its start than `angle_max` allows stop the tract with `angle`. In `transport` mode nothing is re-anchored or tested on leaving: the tract
keeps its heading and only `angle_max` applies. `exit_tol` is apart from
`reanchor_tol` because they ask different things of the data: a test on leaving has
to sit above the disagreement of neighbouring voxels. In the tissue of the sample
dataset (FA at least 0.2) a quarter of the neighbouring voxels differ by more than
0.2 rad, and with the 0.2 rad of the suite's noise-free fields as the test 23% of its
half-tracks ended on it. `exit_delay`, which carried the coast on for that
arc beyond the edge before the test (steps that neither counted towards `coast_max`
nor reset it), is obsolete since 2026-11-23 too: accepted and ignored, with the
warning `mmf:obsoleteExitDelay` when it is not 0; the coast ends at the first trusted
node. A coast longer than `coast_max` voxels stops (`coast`), and so does a
marched coast whose fan closes to a tenth of its cross-section, the density ten
times the ring's (`focus`). `angle_max`, when it is active, applies to the coast's
own rotation.

<a id="agree"></a>**Re-anchoring only where the data agree (`mmf.agree_tol`, 2026-12-02;
default 0.6 rad since 2026-12-04, `Inf` = off).** A trusted node need not carry the tract's own bundle. In the lower crossing of
the FiberCup phantom, 14 of the 48 voxels of the exact crossing region have one CSD
peak, so they are trusted with `mmf.confidence: csd_peaks`, and in 12 of them the
tensor axis lies along bundles 5 to 7. A tract of bundle 2 that was re-anchored there
turned by 62 to 64 degrees at that one node, although it arrived only 10 degrees off
its bundle; these were 55 to 59 % of the turns onto bundles 5 to 7, and another 35 to
37 % were tracts re-anchored in an arm of bundles 5 to 7 after a coast that had bent
(runs of 2026-12-02, `hold_min` 0.1 and 0.2). With `agree_tol` (radians) a tract
coming out of the zone is re-anchored only where the angle between its carried `e1`
and the data's `e1` (modulo sign) is at most `agree_tol`. Where it is larger **the
coast goes on**: the frame is not re-anchored, the data are not read, the node is
reported as coasted (with a confidence at or above `hold_min`, which tells it from a
node of the zone), it does not enter the buffer, its steps count towards `coast_max`,
and the next trusted node is tested again. The angle is the one the retired
`exit_tol` tested, but `exit_tol` stopped the tract there (`exit`); this stops
nothing, and such a tract ends where a coast ends: at the mask, at the FA floor, at
the focus of a marched fan, at `coast_max` or `max_arc`. `meta.mmf.coasted_on_fraction`
is the share of the steps that coasted on in trusted data (they count in
`coasted_fraction` too). On ISMRM 2015 ([below](#ismrm-1204)) 3.2% of the steps of
MMF-4s coasted on in trusted data, with no `coast_max`. A tract that never agrees again
coasts on through white matter until one of those stops; `coast_max` caps it. No
effect with `hold: none` or `mode: transport`.

<a id="follow"></a>**MMF-4c: following the nearest CSD peak inside the zone (`mmf.follow:
csd_peaks`, 2026-12-04; default `none`).** A coast is blind: in the zone the tract reads no data
and runs on what its buffer knew before the zone. But where the zone comes from the
CSD peaks (`mmf.confidence: csd_peaks`: two or more peaks in the voxel) the data inside
it are not empty. They hold one peak for each bundle, and one of them is the tract's
own. With `follow: csd_peaks`, at every node of the zone (confidence below `hold_min`,
no data, or held by `agree_tol`) the tracker looks up the CSD peak nearest the carried
heading. Where that peak lies within `follow_tol` (radians, default 0.6 = 34 degrees)
of the heading, the frame is turned onto it by the smallest rotation and the node is
*guided*. The step from a guided node takes, at its stages in the zone, the curvature
of the peak field instead of the connection of the buffer: the turn from the heading
to the nearest peak at the end of the straight step, in the plane of the two (where no
peak qualifies there, the step keeps the connection of the coast). Where no peak
qualifies at a node the tract coasts exactly as without the option. The direction
looked up at a point is the mean, with the trilinear weights, of the nearest peaks of
the eight voxels around it that lie within the tolerance; it is not used where those
voxels hold less than half of the weight of the voxels that have a peak at all. The
peaks that count are those of `mmf.peak_ratio` in tissue voxels, and with
`tractography.planar` their component across the plane is removed (a peak more than 60
degrees out of the plane does not count). A guided node stays a node of the zone: it
is reported as coasted, it does not enter the buffer, the tensor is not read there,
and where the tract leaves the zone it is re-anchored on the tensor as after any coast
(with `agree_tol` only where the data agree). A step that takes the curvature of the
peak field does not count towards `coast_max`, and the `focus` stop of the march is
not applied at a guided node. `meta.mmf.guided_fraction` is the share of the steps
that end at a guided node (they count in `coasted_fraction` too), and the trace has
`guided` per node. The option works with any confidence and with `hold` or `march`,
and step 2 provisions the peaks from `tractography.csd.*` when the nim has none.
`follow_tol` has to lie above the scatter of a peak about its fibre and below the
angle between two peaks of a voxel (`csd.peak_min_sep`, 45 degrees by default), so
that a tract does not take the peak of the bundle it crosses for its own. MMF-4s
(`hold: march`) with this option and the zone of the CSD peaks (`confidence:
csd_peaks`) is called **MMF-4c** (`config/mmf_dti_mmf4c.yml`); `follow` has no effect
with `hold: none`.

On the circles with a degenerate sector and peaks along the circle (and a radial peak
in the sector, as a crossing gives), every node of the zone is guided and stays within
0.0015 voxel of its circle, with CL or the CSD peaks as the confidence (unit test
`inTheZoneTheTractFollowsTheNearestCsdPeak`). A peak turned by 20 degrees is followed
with the default tolerance and not with 0.2 rad, and the radial peak alone is not
followed. Where only part of the eight voxels qualify, the mean is one-sided and lags
or leads the peak field by up to half a voxel: at the edge of such a sector the coast
then starts 1.4 degrees off the tangent, and the tract is 0.17 voxel off its circle
where the march alone stays within 0.10. On the FiberCup phantom MMF-4c makes 45% more
valid connections than MMF-4s with the CSD-peak zone from the same seeds and about as
few invalid ones ("MMF-4c on FiberCup" below). On ISMRM 2015 it has the highest mean F1
of the four schemes, 0.500 ("MMF-4c and MMF-4s on ISMRM 2015" below).

**The mask and the FA floor are crossed like the zone** (leaving the volume still
stops the tract, `outside`; with `mmf.mask_stop` and `mmf.fa_stop`, the defaults
since 2026-11-27 and 2026-12-01, the half-track is then cut at the mask and at the
FA floor, so these crossings show in a track only with the two keys off): the confidence is NaN outside tissue, which
`advanceFrame` takes for no data, and since 2026-11-24 no data counts as the zone.
The tract crosses a slab of non-tissue on its buffer, held (`hold`) or marched
(`march`), its steps there count towards `coast_max`, they never enter the buffer,
and it is re-anchored where it reaches trusted tissue. From 2026-11-16 until then
it crossed such a slab straight (the connection there, not finite, being taken as
zero, see Termination), and that zero connection entered the buffer, so that a
coast starting within `hold_k` steps after such a run held a reduced curvature, and
a straight one after a run of at least `hold_k` steps; on the crossing-bundles test
fields of the moving-frames suite this put the tracts whose fibre passes through a
box without data just before the crossing onto the other family (up to 2.7 boxes
off their fibre, against 0.65 at most with the change). A seed in the zone has no trusted node
and would coast straight, along the
axis of the filled field described next. **The grace at the seed**
(`mmf.seed_grace`, voxels of arc, an option since 2026-11-25, default `0` = none
since 2026-11-26; advanceFrame `'SeedGrace'`; it matters only with
`mmf.seed_trusted: false`): each half-track reads the data for this arc from its seed whatever
the confidence. The connection is read there, the frame is re-anchored as in trusted
data, and those nodes fill the buffer (a grace node whose own confidence is below
`hold_min` gives the buffer its connection but not its transverse sigma: the data
there are the blended crossing, whose sigma made MMF-4s stop at a false focus);
beyond the grace the scheme applies by the
confidence, so a seed in the zone coasts or marches through it on its own data
rather than along a straight line. Non-tissue stays untrusted in the grace, and the
grace applies to every seed (one within `seed_grace` of the zone reads it there). On
the crossing-bundles test fields of the moving-frames suite, with the seeds on the
entry walls (also those in the zone), a grace of 0.25 box gave a mean largest MMF-4s
error of 1.55 boxes over the 15 cases and 8 of 150 tracts more than a box off their
fibre, against 3.84 and 29 without it; 0.5 gave 1.85 and 9, 1 gave 3.41 and 48: a
longer grace reads the blend of the two bundles longer and sends more seeds onto the
other one. The tracts whose fibre meets the crossing right after the wall stay off
their fibre with any grace. On 2026-11-25 only, `mmf.seed_trusted` was `false` and
`seed_grace` `0.25` by default. No variant tried in the suite (the grace, following
the data until the first trusted node, a pointwise confidence along the seed walls)
fixed the wrong curvature and heading that the blended data give at a seed in the
zone, so since 2026-11-26 the seeds stay in trusted data by default: seed where the
fibres are coherent.
**Seeds only in trusted data**
(`mmf.seed_trusted: true`, the default): such a seed is not tracked
but skipped as `zone` in `meta.mmf.seeds_skipped`, its trace record (with
`debug.trace`) a zero-step one that keeps its confidence. The test is the scheme's
own at a first node, the confidence read as at every node (CL interpolated over the
tissue and eroded by `hold_guard`) finite and below `hold_min`, so that the erosion
also takes the seeds within about `hold_guard` of the zone; seeds at the edge of
the tissue are not taken, as the edge is no zone. The key shares its aim, tracts that
start only in trusted data, and its test with the `TrustedSeeds` of the moving frames
test suite (`runtractographycrossingtest.m`), but where the suite replaces all the
seeds of such a family by as many on the trusted part of its entry wall,
`seed_trusted` drops each seed in the zone and adds none, so fewer tracks result (the
dropped seeds stay counted in `meta.n_seeds`). It differs from
`seeding.cl_min`, which drops whole voxels by their own CL before any tracker runs
(no interpolation, no erosion, absent from `meta.n_seeds`). Neither key drops the
voxels the tensor refit fills (`preprocessing.refit_zeroed_tensors`): at the noisy
edge of a mask their floored tensors are close to linear, CL near 1, and read as
trusted. With
`seed_trusted: false` and `seed_grace: 0` the seed coasts straight, as before
2026-11-16; where the axis of the filled field ties, the seed is skipped as
`no_direction` either way. `seed_trusted: true, seed_grace: 0`, the defaults, give the
tracker of 2026-11-24.

**The trusted nodes must not read the zone.** The held connection comes from the
nodes just before it, and these are exactly where the voxel pipeline would mix the
degenerate voxels in: the spline kernel is global and the jump of the axis at the
edge rings over several voxels, the nodal stencil reaches two voxels, and the
derivative of a jump is of the order of 1/voxel against a curvature of 0.05. With a
scheme on, therefore, the principal axis of the voxels of the zone is first replaced
by the one of the mean dyadic of the trusted voxels around them, from the outside
in; a voxel outside the zone takes its differences from voxels outside it (central
or one-sided); and the nodal tensor is continued into the zone in the same way. The
last two apply to the nodal connection, the default; with `mmf.connection:
derivative` only the axis is filled. Without these the phantoms below read 0.3 to 5
voxels instead of 0.02 to 0.1.

**The march in 3-D.** The planar march of the suite's notes, `dsigma/ds = -sigma^2 +
D`, `dkappa/ds = -kappa sigma`, has a matrix form. In the carried frame, whose
normal plane is rotation-minimizing along the coast, the curvature vector
`a = (Omega_12, Omega_13)` and the transverse block `B_pq = e_p . d e1/d e_q`
(p, q = 2, 3) obey

```
dB/ds = -B^2 + D          the flatness of the connection (the trace is Raychaudhuri's equation)
da/ds = -B' a             the curvature 1-form is closed, as div(kappa e1) = 0 says in the plane
```

and the tracker takes `B_0` and `a_0` as the means over the ring and `D = 0`, so
that with `U = I + (s - s_0) B_0`, `B = B_0 U^-1`, `a = U^-T a_0` and
`u = det U`, which is `1 + sigma_0 (s - s_0)` on a planar field; the coast's density
is `1/u` of the ring's and `u < 0.1` is the stop `focus`. The matrix is not a
luxury: a closure on the trace of `B` would let a fan-out *across* the curvature
change the curvature (circles in the half-planes through an axis have `B = diag(0,
cot(theta)/r)` and constant curvature). On a helix `B_0` turns `a` by the torsion to
first order, which is all that a principal axis says about the torsion. The ring is
kept in the carried frame, so a re-anchoring, which replaces the normal plane by the
data's, turns the ring with it. The derivation and the checks on analytic fields
are in the suite (`doc/MMFtractography_notes.tex`, section on the hold scheme;
`testadvanceFrame` section 11).

### MMF-4s since 2026-12-14: every seed, the buffer filled from the CSD peak, the coast pulled

Sehun, 2026-12-15: "Let's MMF-4s new as the default MMF-4s. No other MMF-4s." MMF-4s is
this scheme alone (schema defaults since PR #19):

- **every seed is tracked** (`mmf.seed_highest_peak: true`). A seed in trusted data is
  tracked as above. A seed in the zone starts on the largest CSD peak of its voxel and
  follows the largest peak within `mmf.follow_tol` (0.6 rad) of its heading until its
  buffer holds `hold_k` (18) connections (`mmf.seed_fill_buffer: true`); it then
  propagates on the buffer's curvature, like any coast, until trusted data;
- **the coast is pulled toward the CSD peaks** (`mmf.coast_pull: 0.25`): at every node
  that coasts on its buffer, where a CSD peak lies within `mmf.follow_tol` of the
  heading, the heading turns toward the peak nearest it by 25% per voxel of arc
  (`1 - 0.75^h` per step); the buffer's curvature is kept.

Results (2026-12-14, HINEC 835af67). FiberCup, all 99 396 seeds, `fibercup_score.py`:

| scheme | valid | invalid | VC % | IC % | NC % | overall |
|---|--:|--:|--:|--:|--:|--:|
| RK4 (cut at the mask) | 12 249 | 19 255 | 12.3 | 19.4 | 68.3 | 1.13 |
| MMF-4a | 11 629 | 19 166 | 11.7 | 19.3 | 69.0 | 1.14 |
| MMF-4s | 11 196 | 3 121 | 11.3 | 3.1 | 85.6 | 1.23 |

ISMRM2015, 74 856 seeds: F1 (Renauld et al. 2023 scorer) RK4 41.7, MMF-4a 48.2, MMF-4s
48.9; F1 (the original 2015 scorer) 43.5, 51.3, 52.7.

`mmf.seed_highest_peak: false`, `mmf.seed_fill_buffer: false` and `mmf.coast_pull: 0`
remain as switches for the variants tried on the way; they are not MMF-4s.

#### Where MMF-4s ends without a connection (FiberCup, 2026-12-15)

Sehun: "Classify the cases of NC by MMF-4s scheme." Each of the 85 077 NC tracts of the
run above was sorted by its short ends (an end in no end region; 109 748 in all), read
from the geometry (the tracker does not store why a tract stopped), first match wins.
Short ends per 100 seeds, same seeds:

| class of the short end | RK4 | MMF-4a | MMF-4s |
|---|--:|--:|--:|
| dies within 3 voxels of a zone seed | 11.7 | 10.4 | 12.0 |
| misses an end region by 1.5 voxels or less | 3.0 | 4.0 | 8.0 |
| hits the side wall in or right after untrusted data | 23.9 | 26.7 | 43.6 |
| stops (FA floor or focus) in or right after untrusted data | 11.4 | 4.7 | 13.4 |
| hits the side wall in trusted data | 28.0 | 31.6 | 28.9 |
| stops in trusted data | 2.2 | 1.8 | 1.9 |
| no step | 2.1 | 2.4 | 2.7 |

The NC that MMF-4s adds over RK4 is almost all one class: the tract hits the side wall
while it coasts through untrusted data or just after it. 59% of those ends still lie in
the seed's own bundle (the coast slid off a bend), 41% in a crossing bundle. Following
the peak from a zone seed is not the cause (12.0 against RK4's 11.7).

#### The second-peak ratio: 0.5 stays (2026-12-15/16)

A stricter `mmf.peak_ratio` shrinks the zone, tried as a cure for that NC (FiberCup and
ISMRM2015, MMF-4s otherwise as above). Zone on FiberCup (2 047 tissue voxels; 185 voxels
of true crossings):

| peak_ratio | zone | true crossings in the zone |
|---|--:|--:|
| 0.5 | 1 037 (50.7%) | 124 (67%) |
| 0.6 | 862 (42.1%) | 103 (56%) |
| 0.7 | 669 (32.7%) | 82 (44%) |
| 0.8 | 455 (22.2%) | 61 (33%) |

About 12% of the zone is true crossing at every ratio: a higher ratio drops crossings as
fast as everything else.

| peak_ratio | FiberCup valid | invalid | NC % | overall | ISMRM2015 F1 (2015 scorer) | F1 (Renauld) |
|---|--:|--:|--:|--:|--:|--:|
| 0.5 | 11 196 | 3 121 | 85.6 | 1.233 | 52.7 | 48.9 |
| 0.6 | 10 322 | 4 888 | 84.7 | 1.234 | 52.9 | 48.7 |
| 0.7 | 9 320 | 9 007 | 81.6 | 1.223 | 53.2 | 49.7 |
| 0.8 | 10 970 | 11 273 | 77.6 | 1.186 | 52.0 | 48.7 |

On FiberCup the NC that goes away becomes IC: once the lower X leaves the zone its
tracts turn there (bundle 2 valid 1 007 at 0.5, 55 at 0.8). On ISMRM2015 the change is
small (NC 1.9% to 1.3%, IC 42.4% to 44.8%). Sehun, 2026-12-16: "Yes, let's keep 0.5 for
all schemes." The default stays 0.5.

<a id="zone-cp-cluster"></a>
#### A zone with fewer false alarms: cluster size and the planar shape (FiberCup, 2026-12-16)

Only about 12% of the default zone on FiberCup is a true crossing; the rest is single
bundle, where the coast is what loses the tract (the NC class above). Two trials, both
off by default (Sehun, 2026-12-16: "Give a try for 1", "Try Planar coefficient CP and
Mode of anisotropy for FiberCup test geometry.", "Apply Clusters size to CP above 0.04
and 0.06."): `mmf.zone_min_cluster` drops the small clusters of a zone, and
`mmf.confidence: cp` takes the zone from the planar shape of the tensor
([the definitions](#cp-zone)). The zones, counted on the voxels (2 047 tissue voxels, 185
voxels of true crossings; clusters of in-plane face neighbours):

| zone | zone (% of tissue) | true crossings in the zone | share of the zone that is a true crossing |
|---|--:|--:|--:|
| `cl_csd` (the default) | 1 037 (50.7%) | 124 (67%) | 12% |
| `cl_csd`, clusters of 5+ | 43.1% | 121 (65%) | 14% |
| `cl_csd`, clusters of 10+ | 38.9% | 121 (65%) | 15% |
| `cl_csd`, clusters of 20+ | 33.1% | 112 (61%) | 17% |
| `cp`, CP above 0.04 | 832 (40.6%) | 131 (71%) | 16% |
| `cp` 0.04, clusters of 5+ | 499 (24.4%) | 125 (68%) | 25% |
| `cp` 0.04, clusters of 10+ | 373 (18.2%) | 117 (63%) | 31% |
| `cp` 0.04, clusters of 20+ | 294 (14.4%) | 102 (55%) | 35% |
| `cp`, CP above 0.06 | 337 (16.5%) | 92 (50%) | 27% |
| `cp` 0.06, clusters of 5+ | 149 (7.3%) | 73 (39%) | 49% |
| `cp` 0.06, clusters of 10+ | 133 (6.5%) | 72 (39%) | 54% |
| `cp` 0.06, clusters of 20+ | 53 (2.6%) | 28 (15%) | 53% |

As a score of a voxel for "true crossing or not" (area under the ROC curve over the
tissue voxels) CP reaches 0.74 and the mode of anisotropy 0.71, where CL reaches 0.58 and
FA 0.57. A stricter second-peak angle, the agreement of the second peak between
neighbours and a CSD refit (lmax 6, peak threshold 0.1) were looked at too; none of them
raised the share of true crossings in the zone as the planar shape with the cluster size
does.

## What is not supported

- `field: csd`. The connection handles of `advanceFrame` are functions of
  position alone, and choosing an FOD peak needs the incoming tangent. Use the
  hinec tracker for CSD.
- `integrator.method: rkf45`. The exponential step has no embedded error
  estimate; the tracker rejects it (`mmf:integrator`).

## Verification

`tests/unit/TestMmfTracker.m` runs the tracker on the rigid-rotation phantom of
`TestIntegratorOrder` (circles of every radius, FA 1 in an annulus) from a seed
on the circle of radius 15.5, for 60 voxels of arc in each direction with
`h = 0.25`, and on the helix of `tests/fixtures/make_synthetic_nim.m` (radius
15, pitch 6, constant curvature and torsion) for 40 voxels each way:

| field | kernel | mode | integrator | max distance from the true curve (voxels) |
|---|---|---|---|---|
| circle | spline | any | euler / rk2 / rk4 | 1.1e-5 / 6e-6 / 5e-6 |
| circle | cubic | transport | euler / rk2 / rk4 | 3.7e-3 / 7e-4 / 7e-4 |
| circle | trilinear | transport | euler / rk2 / rk4 | 2.0e-2 / 1.5e-2 / 1.6e-2 |
| circle | cubic / trilinear | reanchor | rk4 | 4e-5 / 1.4e-4 |
| circle | trilinear | (Euler template) | | 0.48 |
| helix | spline | adaptive | euler / rk2 / rk4 | 1.0e-3 / 3.5e-4 / 5e-6 |

On the circle the exponential step is exact, so with the spline kernel the
residual is the interpolation error of the dyadic field and every mode and
order gives the same 1e-5; the curvature returned with the tract is `1/15.508`
to seven digits and nothing re-anchors at the default tolerance (the drift
stays at `4e-8` rad). With the cubic and trilinear kernels the residual of the
transport mode is dominated by the integration of the connection that jumps at
the voxel faces, which is why the orders separate there and why re-anchoring to
the data after every step (which follows the interpolated circle instead) is a
hundred times better on trilinear data; the adaptive mode keeps the transported
heading on these fields (no step drifts by `1e-3` rad) and coincides with
transport. On the helix the twist is dropped and the residual is the integration
error, with the orders 1, 2 and 4 cleanly separated; the curvature is recovered
to `4e-8`.

The test also pins the tracker contract (`nim_check_tracker_output`, seed
lattice and order, `seed_density`, random jitter, `min_length`, a run across
the chunk boundary of 4000 seeds, a seed that cannot be tracked), the straight
field (a line to roundoff), the sign alignment of the connection across the
flip locus of the principal axis, the precedence of `propagation_mask` over
the brain mask, the termination reasons (`max_arc`, `angle`, `outside`) with every
integrator, and, since 2026-11-16, the straight runs through non-tissue (beyond the
mask, through an FA cliff, with no `fa` or `outside_mask` stop), `angle_max` on both
the step and the data's heading (a 90-degree interface between bundles with
the stages straddling the swap plane, and the crossing fixture at eight
sub-voxel seed phases: every mode stops with `angle` and no track has a kink
above `angle_max`), the safety ceiling when `angle_max` is disabled (a stage within
`gradient_delta` of a swap plane stops with `no_direction`; a stage exactly on it,
where the connection is not finite, is now crossed), the
one-sided stencil at a volume face, a non-finite voxel in a spline field, the
per-step trace and the rejection of `rkf45` and `csd`.

For `mmf.hold` it runs the phantoms with the voxels of a zone turned into pancakes,
CL 0 and the axis 90 degrees off, with the preset's settings. Without the scheme
every one of these tracts stops at the zone (`angle`):

| field | zone | seeds | max distance from the true curve (voxels) |
|---|---|---|---|
| circles | sector of 20 degrees, 4 to 8 voxels of arc | 32 phases at 4 radii | 0.04 median, 0.10 worst |
| log spirals, 60 degrees, outwards | annulus of 3 voxels, 6 of arc | 24 phases at 3 radii | 0.02, 0.05 |
| the same, inwards | | 24 phases at 3 radii | 0.02, 0.07 |
| helix of the fixture | sector of 40 degrees, 11 of arc | 1, at the end of the coast | 0.04 |
| crossing of the fixture | the 7 voxels of band B | 8 phases | 0, straight to the far face |

Without the filling of the zone and the one-sided stencils of the section above the
circles read 1.0 and 1.5 voxels, the spirals outwards 1.2 and 1.8, and the helix 2.6. The test also pins that the scheme changes
nothing without a zone; that `exit_tol` is ignored (band A turned by 30 degrees beyond
the crossing: the same tracts, re-anchored and going on, with `exit_tol` 0, 0.2 and 1 as
without it; until 2026-11-23 `exit_tol` 0.2 stopped them, `exit`); `coast`; `focus` (rays through
a point in 3-D, at r/r_0 = 0.32 where the cross-section is a tenth); that a tract beside
low-CL voxels below the FA floor
or outside the mask does not coast; the ring across a re-anchoring (circles in a tilted
plane, two sectors fewer trusted nodes apart than the ring holds: the march stays in
the plane to 0.04 voxel, against 0.4 to 0.6 with the ring left behind); that the FA floor and the mask inside the zone end the half-track with `mmf.fa_stop` and `mmf.mask_stop` and are crossed without them; that `exit_delay` is
ignored; the
share of the zone and its warning at 40%; that `hold_min` and `hold_k` reach the
scheme; the signs of the axial data; the trace and the rejected inputs.

<a id="angle-max"></a>
### angle_max is not needed with the scheme

With the scheme on, the tract transports its frame wherever the data are degenerate,
and these are the places where the data's axis turns sharply. `angle_max` then
has little left to do, and the scheme's own exit test did that until it was made
obsolete on 2026-11-23; since then nothing tests the direction on leaving the zone
with `angle_max: 0`. (The numbers of this
section and the next were measured before 2026-11-16, when tracts stopped at the mask
and the FA floor; from then until `mmf.mask_stop` (2026-11-27) and `mmf.fa_stop`
(2026-12-01) they ran on through non-tissue, see Termination, and the
scores would have to be measured again.) With `angle_max` off the stops it made become
exits, and the scores do not move:

| `angle_max` | streamlines | valid | wrong path | overlap | overreach | mean F1 | bundles | mean length |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| `mmf_dti_march`, 225 | 47874 | 53.5% | 5.8% | 0.476 | 0.325 | 0.495 | 23 | 45.3 |
| `mmf_dti_march`, 0 (the preset) | 47979 | 53.2% | 6.4% | 0.477 | 0.329 | 0.495 | 23 | 46.5 |

So the preset runs with `angle_max: 0`.

<a id="on-data"></a>
### MMF-4s on data

The ISMRM 2015 phantom has a ground truth. These rows come from the scorer of
`bin/run_ismrm_scoring.sh` (scilpy 2.3, `scil_tractogram_segment_with_ROI_and_score`;
point `ISMRM_VENV` at an environment that has it), with `--save_wpc_separately` for the
wrong-path column. The phantom has 25 ground-truth bundles, each defined by two end
regions (head and tail), a containment mask and, for some, an inclusion mask or length
bounds; the scorer sorts every streamline against those definitions and compares the
accepted ones with the true bundles voxel by voxel. The columns, here and in the
`angle_max` table above:

- **streamlines** — the tracks the run produced and kept.
- **valid** — streamlines assigned to a bundle: both ends in its two end regions,
  every point inside its containment mask, its extra conditions met. A streamline
  can qualify for several bundles, so this is unique streamlines as a share of all.
- **wrong path** — streamlines that connect the right two end regions of a bundle but
  leave its mask on the way or fail its length or inclusion rule: right endpoints,
  wrong route. Unique, and valid for no bundle. The rest, not shown, have an end in
  no end region at all (stopped in white matter, or in the wrong region).
- **overlap** (OL) — per bundle, the fraction of the true bundle's voxels that its
  valid streamlines pass through; averaged over the bundles, a bundle without a
  valid streamline counting 0. Recall of the bundle's volume.
- **overreach** (OR) — per bundle, the voxels those streamlines visit outside the
  true bundle as a fraction of the true bundle's voxel count (so it can exceed 1);
  averaged the same way. The volume added that is not there.
- **mean F1** — per bundle the Dice score `2 TP / (2 TP + FP + FN)` on voxels (TP the
  true voxels covered, FP the voxels covered outside the bundle, FN the true voxels
  missed), averaged over the bundles; a missing bundle counts 0.
- **bundles** (VB) — how many of the 25 bundles have at least one valid streamline.
- **mean length** — the mean arc length of the streamlines, voxels.

Valid and overlap are recall-like, wrong path and overreach precision-like, and F1
balances the two per bundle. All seeds with FA at least 0.1 in the mask,
`termination.fa_min: 0.08`, `min_arc: 15`, `max_arc: 400`:

| config | streamlines | valid | wrong path | overlap | overreach | mean F1 | bundles | mean length |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| `mmf_dti_march` (with `angle_max` 225) | 47874 | 53.5% | 5.8% | 0.476 | 0.325 | 0.495 | 23 | 45.3 |

This row was run with the `angle_max` of 225 that the preset has since dropped (see
above). The settings were chosen on half the seeds, by a
local reimplementation of the scorer's rules that read F1 about 0.01 lower and kept the
order: `hold_min` 0.15 to 0.2, `hold_guard` 0.5, `exit_tol` 0.5 to 0.8 (obsolete since 2026-11-23) and `coast_max`
12 to 20 were the best of those tried, 0.15 with the higher F1 and 0.2 with fewer wrong
paths; `hold_min` 0.25 and `hold_guard` 1 cost overlap. `hold_min` 0.2 is 39% of this
phantom's tissue voxels.

On the sample dataset there is no ground truth, and its anisotropy is low: the median
CL over the tissue is 0.2, so the default floor marks 51% of the tissue voxels and the
tracker warns. A floor that coasts half of the arc is not detecting crossings: lower
it there.

### The FiberCup setting (`config/fibercup_mmf4s.yml`, 2026-12-03)

On the FiberCup phantom (three slices of tissue, 3 mm, 64 directions at b 1500) MMF-4s
runs with the settings that the tests of 2026-11-27 to 2026-12-03 selected, kept
together in `config/fibercup_mmf4s.yml`: the hold confidence from the number of CSD
peaks (`mmf.confidence: csd_peaks`, `mmf.peak_ratio` 0.5), the floor `mmf.hold_min`
0.2, a buffer of 18 trusted nodes (`mmf.hold_k` 18, 3 voxels of path at the step of
1/6 voxel) and the re-anchor rule at 0.6 rad (`mmf.agree_tol` 0.6, 34 degrees). The
run tracks in the plane of the phantom (`planar: xy`), stops at the mask and at the FA
floor (`termination.fa_min` 0.03), removes no short tract and seeds 49 points per
voxel (100 499 seeds). These are settings of this phantom. Since 2026-12-04 the buffer
of 18 nodes and the rule at 0.6 rad are the schema defaults of MMF-4s. Its zone has
changed twice since: from 2026-12-05 `config/fibercup_mmf4s.yml` had the zone of the
tensor CL (["MMF-4s with the CL zone on FiberCup"](#fibercup-cl) below), and since
2026-12-09 it has the combined zone, the schema default
(["The combined zone of MMF-4s"](#fibercup-clcsd) below). The setting of this
section, on which the scores of this section and of the next were measured, is
`fibercup_mmf4s` with `--set mmf.confidence=csd_peaks`. `hold_min` 0.2 is the one floor
kept since 2026-12-03; 0.1 was run beside it until then.

The rows below are scores of `scripts/fibercup_score.py` (the connectivity protocol of
Côté et al. 2013 as in Table I of Aydogan and Shi 2021: end points only, tolerance 0,
no length filter) for the runs of 2026-12-02 (RK4, MMF-4a) and 2026-12-03 (MMF-4s).
NC, IC and VC are the shares of the tracts with no connection, an invalid and a valid
connection, VB the bundles found (of 7), IB the invalid bundles, and overall =
sqrt(IC^2 + NC^2 + (1 - VC)^2) with the three rates in [0, 1], 0 being perfect.
MMF-4s tracks only the seeds in trusted data (`mmf.seed_trusted`), 39 383 of the
100 499, so the two baselines are also scored on those seeds. RK4 has no stop at the
mask; its tracts are cut at the mask before they are scored.

| run | tracts | VB | IB | NC % | IC % | VC % | overall | VC/(VC+IC) % |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| MMF-4s, CSD-peak zone | 39 383 | 7 | 19 | 81.6 | 2.6 | 15.8 | 1.17 | 86.0 |
| RK4, on the seeds of MMF-4s | 39 383 | 6 | 16 | 62.1 | 20.0 | 17.9 | 1.05 | 47.1 |
| MMF-4a (`mmf.hold: none`), on the seeds of MMF-4s | 39 382 | 6 | 25 | 65.0 | 17.8 | 17.2 | 1.07 | 49.2 |
| RK4, all its seeds | 99 396 | 6 | 17 | 68.3 | 19.4 | 12.3 | 1.13 | 38.9 |
| MMF-4a, all its seeds | 99 391 | 6 | 29 | 69.0 | 19.3 | 11.7 | 1.14 | 37.8 |

MMF-4s is the only one of the three that finds all 7 bundles: bundle 2, which crosses
bundles 5 to 7 in the lower X, has 290 valid tracts against none for RK4 and for
MMF-4a. It makes 1 010 invalid connections where they make 7 889 and 6 991 from the
same seeds, so 86% of its connections are valid against 47 and 49%. It leaves more
tracts without a connection, and that puts its overall score behind: seed by seed,
where RK4 makes an invalid connection MMF-4s makes a valid one from 9.2% of the seeds,
an invalid one from 5.1% and none from 85.7%, and the overall score counts a tract
without a connection more than a wrong connection whenever NC is above IC. Those
tracts end during a coast, mostly at the side wall of the tissue near a crossing.
With the rule at 1.0 rad the same run has VC 17.1%, IC 4.9% and overall 1.14, and
without the rule VC 17.5%, IC 9.0% and overall 1.11: the rule exchanges invalid
connections for no connection.

The scoring regions are a re-creation (`scripts/fibercup_prepare.py`), not the
Tractometer's original mask, so these rows compare with each other and not digit for
digit with the published Table I (NC / IC / VC / overall: SD_STREAM 80.4 / 1.0 / 18.6
/ 1.14, iFOD1 73.4 / 7.7 / 19.0 / 1.10, iFOD2 77.8 / 7.5 / 14.7 / 1.16, PTT 65.6 / 4.9
/ 29.4 / 0.96).

### MMF-4c on FiberCup (`config/fibercup_mmf4c.yml`, 2026-12-04)

MMF-4c is the FiberCup setting of MMF-4s with `mmf.follow: csd_peaks` (`follow_tol` 0.6
rad): the same confidence (the CSD peaks), floor, buffer and re-anchor rule, and inside
untrusted data the tract follows the CSD peak nearest its heading instead of coasting
on its buffer. MMF-4s in this section is that setting, with the CSD-peak zone.
The four schemes of a FiberCup test, RK4, MMF-4a, MMF-4s and MMF-4c, were run at one
commit (de577b1) on 2026-12-04, at 49 seeds per voxel, and scored as in the table
above. RK4, MMF-4a and MMF-4s repeat their runs of 2026-12-02 and 2026-12-03 point for
point. MMF-4s and MMF-4c track the same 39 383 seeds, and the two baselines are scored
on those seeds.

| run | tracts | VB | IB | NC % | IC % | VC % | overall | VC/(VC+IC) % |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| RK4, on the seeds of MMF-4s | 39 383 | 6 | 16 | 62.1 | 20.0 | 17.9 | 1.05 | 47.1 |
| MMF-4a, on the seeds of MMF-4s | 39 382 | 6 | 25 | 65.0 | 17.8 | 17.2 | 1.07 | 49.2 |
| MMF-4s, CSD-peak zone | 39 383 | 7 | 19 | 81.6 | 2.6 | 15.8 | 1.17 | 86.0 |
| MMF-4c, `fibercup_mmf4c` | 39 383 | 7 | 20 | 74.3 | 2.8 | 22.8 | 1.07 | 89.0 |
| MMF-4c with `follow_tol` 0.4 | 39 383 | 7 | 23 | 77.8 | 4.1 | 18.0 | 1.13 | 81.4 |
| MMF-4c with `follow_tol` 0.8 | 39 383 | 7 | 22 | 70.4 | 5.2 | 24.4 | 1.03 | 82.4 |

MMF-4c makes more valid connections than each of the three other schemes (8 992 valid
tracts against 7 030 for RK4, 6 775 for MMF-4a and 6 221 for MMF-4s) and keeps the
invalid connections about as low as MMF-4s (1 111 against 1 010, where RK4 and MMF-4a
make 7 889 and 6 991). Seed by seed against MMF-4s it gains 4 416 valid tracts and loses
1 645, a net of 2 771, which is 4.5 standard errors taken over groups of neighbouring
seeds; the tracts without a connection fall by 2 872 (4.7) and the invalid connections
rise by 101 (0.8). Its overall score is that of MMF-4a and still behind RK4, because
three of four tracts end without a connection: where RK4 makes an invalid connection,
MMF-4c makes a valid one from 21.6% of the seeds (MMF-4s 9.2%), an invalid one from
4.8% (5.1%) and none from 73.6% (85.7%).

The gain is at the crossings. Bundle 2 has 1 547 valid tracts against 290 with MMF-4s
and none with RK4 and MMF-4a; of the half-tracks that come into the lower X on bundle
2, 56.6% pass straight against 30.2%. Bundles 3 to 7 have 191, 4 115, 1 620, 674 and
669 valid tracts against 139, 3 830, 1 004, 352 and 287. Bundle 1, the U at the top,
loses: 176 against 319 (1.8 standard errors). Its lost tracts end where the U touches
the horizontal bundle and in its right arm. A reading of this, not tested further:
where two bundles touch at a small angle the peak nearest the heading can be that of
the other bundle, and a peak carries no bend, whereas the buffer of MMF-4s keeps the
bend of the U.

The tolerance: 0.4 rad is worse than 0.6 rad in every rate. 0.8 rad (45.8 degrees) has
the best overall score, with 626 more valid tracts than 0.6 rad and 938 more invalid
connections; it lies above the smallest angle between two CSD peaks of a voxel
(`csd.peak_min_sep`, 45 degrees), and at the lower X 14.1% of the half-tracks on bundle
2 turn into the other bundle against 3.2% at 0.6 rad. The default stays 0.6 rad.

What MMF-4c reads: 42.3% of all its steps follow a CSD peak, which is 93% of its steps
in untrusted data (52% of the tissue here). In trusted data it marches the connection
of the tensor field as MMF-4s does; inside untrusted data its direction comes from the
CSD peaks. RK4 and MMF-4a read the tensor field only, so the table compares schemes
with different inputs.

<a id="fibercup-cl"></a>
### MMF-4s with the CL zone on FiberCup (2026-12-05)

With the definitions of 2026-12-04 MMF-4s read the tensor alone, so on 2026-12-05 it
was run on the phantom with the zone of the tensor CL (`fibercup_mmf4s` with `--set
mmf.confidence=cl` at 0ad54d6; `config/fibercup_mmf4s.yml` gave the same options from
then until 2026-12-09, when the combined zone of the [next section](#fibercup-clcsd)
replaced the CL zone) and compared with the runs of 2026-12-04. CL is below 0.2 in 76.5% of the tissue
voxels of this phantom (the CSD peaks: 52%), and the tracker warns that at this floor
the zone is the tissue rather than its crossings. MMF-4s tracks the 12 066 seeds that
CL trusts (87 330 lie in its zone), and 11 701 of them are trusted by the CSD peaks
too. All five runs on those 11 701 seeds, scored as above:

| run | VB | IB | NC % | IC % | VC % | overall | VC/(VC+IC) % | valid tracts |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| RK4, cut at the mask | 6 | 15 | 53.9 | 16.3 | 29.8 | 0.90 | 64.7 | 3 485 |
| MMF-4a | 6 | 19 | 61.3 | 12.6 | 26.1 | 0.97 | 67.5 | 3 054 |
| MMF-4s, CL zone (`fibercup_mmf4s`) | 6 | 6 | 87.9 | 0.3 | 11.8 | 1.25 | 97.4 | 1 378 |
| MMF-4s, CSD-peak zone | 7 | 11 | 72.3 | 2.8 | 24.9 | 1.04 | 90.0 | 2 916 |
| MMF-4c, `fibercup_mmf4c` | 7 | 10 | 64.1 | 2.8 | 33.1 | 0.93 | 92.2 | 3 874 |

As run, on its 12 066 seeds, MMF-4s with the CL zone has NC 88.2%, IC 0.3%, VC 11.5% and
overall 1.25. Its tracts coast in 56% of their steps, and half of its half-tracks end at
the side wall of the mask. Bundle 1, which CL leaves almost entirely untrusted, has no
valid tract, and bundle 2 has 4. With the CSD-peak zone the same scheme makes 1 538 more
valid tracts from these seeds (3.9 standard errors, taken over groups of seeds as
above). MMF-4c makes the most valid tracts and finds all 7 bundles; seed by seed it
gains 389 valid tracts on RK4 (1.9 standard errors) and 820 on MMF-4a (2.8), and makes
1 574 fewer invalid connections than RK4 (3.6). By the overall score RK4 is first on
these seeds, because MMF-4c leaves more tracts without a connection. At the lower X,
52% of the half-tracks that come in on bundle 2 pass straight with MMF-4c, 28% with
MMF-4s with the CL zone (26% turn into bundles 5 to 7), and none with RK4 and MMF-4a.
These seeds lie where CL is high, away from the crossings, so every run scores better
on them than over all its seeds. A lower `hold_min` for CL on this phantom has not been
tried.

<a id="fibercup-clcsd"></a>
### The combined zone of MMF-4s (2026-12-09)

Since 2026-12-09 the zone of MMF-4s is the overlap of the two zones above
(`mmf.confidence: cl_csd`, [the definition](#cl-csd)): a voxel is untrusted only where
the tensor CL is below 0.2 and the CSD has two or more peaks (`peak_ratio` 0.5). Of the
2 047 tissue voxels of the phantom, CL is below 0.2 in 1 565 (76.5%), the CSD has two or
more peaks in 1 065 (52.0%), and both hold in 1 037 (50.7%): the CL zone nearly contains
the CSD-peak zone, so the combined zone is the CSD-peak zone without 28 voxels whose CL
is 0.2 or more. Every tissue voxel has at least one CSD peak, so the rule for a voxel
without a peak does not come into play here. MMF-4s was run with it on the same day
(`fibercup_mmf4s --set mmf.confidence=cl_csd` at 8879139; `config/fibercup_mmf4s.yml`
gives the same options since then). It tracks 39 748 seeds, exactly those that the CL
zone or the CSD-peak zone trusts (12 066 and 39 383, with 11 701 in both). Scored as
above, with the two baselines on its seeds and the two earlier zones as run:

| run | tracts | VB | IB | NC % | IC % | VC % | overall | VC/(VC+IC) % | valid tracts |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| MMF-4s, combined zone (`fibercup_mmf4s`) | 39 748 | 7 | 21 | 80.8 | 3.2 | 16.0 | 1.17 | 83.5 | 6 362 |
| RK4, on the seeds of the combined zone | 39 748 | 6 | 16 | 62.3 | 19.9 | 17.7 | 1.05 | 47.1 | 7 054 |
| MMF-4a, on the seeds of the combined zone | 39 747 | 6 | 25 | 65.2 | 17.7 | 17.1 | 1.07 | 49.2 | 6 804 |
| MMF-4s, CSD-peak zone, as run | 39 383 | 7 | 19 | 81.6 | 2.6 | 15.8 | 1.17 | 86.0 | 6 221 |
| MMF-4s, CL zone, as run | 12 066 | 6 | 6 | 88.2 | 0.3 | 11.5 | 1.25 | 97.4 | 1 385 |

The three zones of MMF-4s and the two baselines on the 11 701 seeds that the CL zone and
the CSD-peak zone both trust:

| run | VB | IB | NC % | IC % | VC % | overall | VC/(VC+IC) % | valid tracts |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| RK4, cut at the mask | 6 | 15 | 53.9 | 16.3 | 29.8 | 0.90 | 64.7 | 3 485 |
| MMF-4a | 6 | 19 | 61.3 | 12.6 | 26.1 | 0.97 | 67.5 | 3 054 |
| MMF-4s, CL zone | 6 | 6 | 87.9 | 0.3 | 11.8 | 1.25 | 97.4 | 1 378 |
| MMF-4s, CSD-peak zone | 7 | 11 | 72.3 | 2.8 | 24.9 | 1.04 | 90.0 | 2 916 |
| MMF-4s, combined zone | 7 | 11 | 70.5 | 3.2 | 26.3 | 1.02 | 89.0 | 3 074 |

On this phantom the combined zone scores like the CSD-peak zone and far better than the
CL zone. Seed by seed, with standard errors over groups of neighbouring seeds as above:
against the CSD-peak zone, on its 39 383 seeds, the valid tracts go from 6 221 to 6 340
(1 429 gained, 1 310 lost, a net of 119, 0.6 standard errors), the invalid connections
rise by 223 (2.3) and the tracts without a connection fall by 342 (1.6). The change is
not even over the bundles: bundles 2 and 5 gain 149 and 309 valid tracts, bundles 4 and
7 lose 145 and 120. Against the CL zone, on its 12 066 seeds, the combined zone makes
1 711 more valid tracts (3.7 standard errors) and 370 more invalid connections (2.8).
Against the baselines on its own seeds it makes 692 fewer valid tracts than RK4 (1.7)
and 442 fewer than MMF-4a (1.6), and 6 662 and 5 776 fewer invalid connections (5.9 and
6.1); it is the only one of the three with all 7 bundles, and its overall score stays
behind because four of five of its tracts end without a connection.

At the lower X, 40.7% of the half-tracks that come in on bundle 2 pass straight (30.2%
with the CSD-peak zone, none with RK4 and MMF-4a) and 5.5% turn into bundles 5 to 7;
bundle 2 has 439 valid tracts against 290. Of the steps of the run 45.0% are coasted
(1.9% coasted on in trusted data under the rule) and 2.3% re-anchored; the half-tracks
end at the mask (88.4%), at the FA floor (9.2%) or at the focus of a marched fan (2.4%).
The zone is still 51% of the tissue, above the 40% at which the tracker warns
(`mmf:holdZone`): the combined zone removes the single-bundle stretches that CL alone
marks, not the share of the tissue that the CSD calls a crossing.

Tract by tract the runs of the three zones are not copies of each other outside their
zones: the zone of the voxels enters the field that every node reads
([above](#cl-csd)), so of the 39 383 seeds that the CSD-peak zone and the combined
zone both track, 38 535 give two tracts that differ by more than 1e-6 voxel at some
point or in their length, most of them by very little (the first steps differ by a
median of 3e-4 rad). The comparison above is therefore by the class of each tract, not
by its points.

Not run with the combined zone: ISMRM 2015 (its rows [below](#ismrm-1204) are MMF-4s
with the CL zone) and any dataset without the CSD.

<a id="ismrm-1204"></a>
### MMF-4c and MMF-4s on ISMRM 2015 (2026-12-04)

The four schemes on the ISMRM 2015 phantom with the definitions of 2026-12-04: RK4
(`algorithm: hinec`), MMF-4a (`mmf.hold: none`), MMF-4s (`config/mmf_dti_march.yml` as
it was then: the zone of the tensor CL, 18 nodes, the rule at 0.6 rad) and MMF-4c
(`config/mmf_dti_mmf4c.yml`). Since 2026-12-09 that preset runs MMF-4s with the combined
zone, which has not been scored on this phantom; the MMF-4s of this section is the
preset with `--set mmf.confidence=cl`. The settings and the scorer are those of
["MMF-4s on data"](#on-data) above (`termination.fa_min` 0.08, `min_arc` 15, `max_arc`
400, one seed in each of the 74 856 voxels of the mask with FA at least 0.1), with the
stops at the mask and at the FA floor and `hold_min` 0.2. MMF-4s and MMF-4c ran at
0ad54d6 with their settings given by `--set` (the presets of this commit give the same
options); RK4 and MMF-4a are the runs of 2026-12-03, which ran again at 0ad54d6 to the
same track files, byte for byte.

MMF-4s and MMF-4c track only the seeds in trusted data, and their zones trust different
seeds: CL is below 0.2 in 37.9% of the tissue voxels, so MMF-4s tracks 41 942 seeds; the
CSD peaks call 24.7% untrusted, so MMF-4c tracks 60 165; 38 398 seeds are trusted by
both. The first four rows give each scheme as run, the last four all of them on the
seeds both trust, where the scorer's decision for each tract is kept and OL, OR and F1
are recomputed from the valid tracts of those seeds (the recomputation repeats the
scorer's numbers of every whole run). VB counts the bundles with a valid tract, of the
26 in the scorer's configuration.

| run | seeds | streamlines | valid | VB | OL | OR | mean F1 |
|---|--:|--:|--:|--:|--:|--:|--:|
| RK4 | 74 856 | 58 423 | 32 696 | 22 | 0.378 | 0.236 | 0.417 |
| MMF-4a | 74 856 | 58 172 | 31 101 | 23 | 0.501 | 0.415 | 0.482 |
| MMF-4s, `mmf_dti_march` | 41 942 | 35 532 | 20 333 | 23 | 0.450 | 0.314 | 0.473 |
| MMF-4c, `mmf_dti_mmf4c` | 60 165 | 54 702 | 31 852 | 24 | 0.521 | 0.429 | 0.500 |
| RK4, on the seeds both trust | 38 398 | 36 504 | 21 607 | 22 | 0.351 | 0.188 | 0.408 |
| MMF-4a, on the seeds both trust | 38 398 | 36 427 | 20 625 | 23 | 0.448 | 0.310 | 0.465 |
| MMF-4s, on the seeds both trust | 38 398 | 35 449 | 20 308 | 23 | 0.450 | 0.314 | 0.473 |
| MMF-4c, on the seeds both trust | 38 398 | 36 350 | 22 110 | 23 | 0.467 | 0.335 | 0.478 |

MMF-4c has the highest mean F1, as run and on the same seeds, and the most bundles.
The moving-frame schemes lead RK4 by overlap, at a higher overreach. Seed by seed (the
change in valid tracts, with the standard error over blocks of 4 and of 8 voxels of
seeds, the larger taken), MMF-4c makes 1 802 more valid tracts than MMF-4s on the seeds
both trust (8.8 standard errors) and 1 936 more than MMF-4a on the seeds the CSD peaks
trust (6.7). Against RK4 the change is small (+373 on the seeds the CSD peaks trust,
0.9 standard errors; +503 on the seeds both trust, 1.7), so the higher F1 of MMF-4c
comes from valid tracts that cover more of each bundle. MMF-4s makes 1 345 fewer valid
tracts than RK4 on the seeds CL trusts (4.1) and about as many as MMF-4a (-366, 1.4),
with a higher F1 than both.

In the zone MMF-4s took 20.4% of its steps and MMF-4c 7.0% (4.9% followed a CSD peak;
every voxel of its zone has a peak that counts), and 3.2% and 1.7% of the steps coasted
on in trusted data (`agree_tol`). The half-tracks of MMF-4s ended at the FA floor
(76.1%), at the mask (18.1%) or at the focus of a marched fan (5.8%), those of MMF-4c at
83.2%, 15.0% and 1.8%. Four more runs started with these give: MMF-4s with the CSD-peak
zone (18 nodes, 0.6 rad) F1 0.486, MMF-4s with the defaults of 2026-12-03 (CL, 3 nodes,
no rule) 0.472, MMF-4c with those defaults (the CL zone, following the CSD peaks) 0.486,
and MMF-4a 0.482 again. On this phantom the buffer of 18 nodes and the rule at 0.6 rad
thus change the F1 of MMF-4s by 0.001.

## Files

- `src/nim_tractography/nim_tractography_mmf.m` — the tracker (seeds, field,
  connection handles, termination, metadata)
- `src/nim_tractography/advanceFrame.m` — the scheme
- `config/mmf_dti_march.yml` — tracker config: `algorithm: mmf`, CF4, spline kernel,
  MMF-4s (the schema defaults: the combined zone of the tensor CL and the CSD peaks, 18
  nodes, the rule at 0.6 rad; the zone of CL alone on a dataset without the CSD)
- `config/mmf_dti_mmf4c.yml` — the same with the zone and the direction in it from the
  CSD peaks: MMF-4c on brain data
- `config/fibercup_mmf4s.yml` — the scored config of the FiberCup phantom: MMF-4s with
  the combined zone (since 2026-12-09), `hold_min` 0.2, a buffer of 18 nodes and the
  re-anchor rule at 0.6 rad; with `--set mmf.confidence=cl` the zone of the tensor CL
  (2026-12-05 to 2026-12-09), with `--set mmf.confidence=csd_peaks` the FiberCup setting
  of 2026-12-03
- `config/fibercup_mmf4c.yml` — the same with the zone and the direction in it from the
  CSD peaks (`mmf.confidence` and `mmf.follow: csd_peaks`): MMF-4c
- `tests/unit/TestMmfTracker.m`
