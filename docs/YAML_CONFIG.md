# HINEC Configuration Reference

<!-- GENERATED FILE - do not edit by hand.
     Regenerate with:  nim_config_docs('docs/YAML_CONFIG.md')
     Source of truth:  src/nim_utils/nim_config_schema.m -->

Configuration is YAML with **two levels of nesting** below a section
(`section` -> `group` -> `key`). A third level is a parse error, deliberately:
deeper nesting was judged more confusing than helpful.

Every key is optional. Anything you omit takes the default below, so a working
config can be very short.

## Minimal example

```yaml
tractography:
  algorithm: hinec
  seeding:
    roi: [SLF_L, SLF_R]
```

## Overriding from the command line

Every parameter in this reference can be overridden with `--set`, on both
`bin/run_hinec.sh` and `bin/run_tractography.sh`:

```bash
./bin/run_tractography.sh hinec_dti --set tractography.integrator.step=0.05
./bin/run_tractography.sh hinec_dti --set integrator.step=0.05    # section assumed
./bin/run_tractography.sh hinec_dti --set upsample=2              # bare leaf, if unique
./bin/run_hinec.sh data/x x.mat config/y.yml --set preprocessing.run_eddy=false
./bin/run_tractography.sh hinec_dti --set seeding.roi=[41,42]     # lists
```

Overrides are checked against the schema. An unknown or mistyped key is an
error, never a silent no-op. A bare leaf name that is ambiguous (`method`,
`fa_min`) is rejected with the candidate full paths.

## Parameters

The **Applies to** column says which tracking algorithms actually read the
parameter. A key marked `hinec` is ignored by `standard`, `mmf` and `stitching`.

### `tractography`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `algorithm` | string | `hinec` | all | Tracking algorithm. hinec = interpolated streamlines (RK); mmf = moving frames tractography (advanceFrame: the frame is transported by the connection of the data, exponential step; docs/MMF_TRACTOGRAPHY.md); standard = FACT; stitching = short tractlets; template = the minimal worked example of the tracker interface (docs/TRACKER_INTERFACE.md). |
| `field` | string | `dti` | hinec, mmf, stitching | Direction source. dti = DTI principal eigenvector; csd = CSD FOD peaks (hinec and stitching; mmf is dti only). |
| `planar` | string | `none` | all | Track in a plane (field dti; 2026-12-01). xy, xz or yz = before tracking, the principal eigenvector of every voxel loses its component along the normal of that plane of the voxel axes (the third axis, across the slices, for xy) and is brought back to unit length (nim_field), so that every tracker keeps the coordinate of its seed along that axis and no tract leaves through the two faces of a slab; algorithm mmf also leaves the derivative along that normal out of its connection, so that a coast of mmf.hold stays in the plane as well. For a flat phantom, where the fibres lie in the plane and that component is noise: on FiberCup (three slices of tissue) the axis tilts out of the plane by a median of 4 degrees, and 24 to 46% of the tracts of 2026-11-27/30 left the tissue through its top or bottom before they reached an end region. The in-plane direction of each voxel is unchanged; the eigenvalues, FA, the masks, the seeds and the confidence of mmf.hold are left as they are. none, the default = off (three-dimensional tracking). Rejected with field: csd. |
| `act` | logical | `false` | hinec | Anatomically constrained tracking using WM/GM/CSF masks. |
| `diagnostics` | logical | `true` | all | Write per-run diagnostic reports. |

#### `tractography.integrator`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `method` | string | `rk4` | hinec, mmf, stitching | Numerical stepping scheme. NOTE: this is a method NAME, not an order claim. rkf45 here is Dormand-Prince: it advances on the 5th-order solution and uses the embedded 4th-order one only to size the next step. For mmf: euler, rk2, rk4 select the Lie group integrator of order 1, 2, 4 (Lie-Euler, exponential midpoint, CF4) around the exponential step; rkf45 is rejected (no embedded error estimate exists for it). |
| `step` | numeric | `0.2` | all | Integration step in voxels. Fixed step, or the initial step for rkf45. |
| `tolerance` | numeric | `0.01` | hinec | Adaptive error tolerance in voxels. rkf45 ONLY. |
| `step_min` | numeric | `0.01` | hinec | Minimum adaptive step. rkf45 ONLY. |
| `step_max` | numeric | `1` | hinec | Maximum adaptive step. rkf45 ONLY. |
| `safety` | numeric | `0.9` | hinec | Adaptive step safety factor. rkf45 ONLY. |
| `adaptive` | logical | `true` | hinec | Adaptive step-size control. rkf45 ONLY. rkf45 with adaptive:false is fixed-step RKF45 (a real third mode, kept for completeness). |

#### `tractography.interpolation`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `method` | string | `trilinear` | hinec, mmf, stitching | Spatial interpolation kernel for the direction field. These differ in SMOOTHNESS, which caps how much of an integrator formal order is reachable: a Runge-Kutta method of order p needs a right-hand side with p continuous derivatives. trilinear is C0 (kinked at every voxel face), cubic is C1 (Keys cubic convolution, NOT a spline - its second derivative jumps), spline is C2 (a genuine cubic spline). Measured here: RK4 reaches observed order 2.00 on trilinear, 3.06 on cubic and 4.00 on spline - one order per continuous derivative, on an unchanged tableau. |
| `upsample` | numeric | `1` | hinec, mmf | Spatial sampling factor for the direction field: the field is sampled on a grid of spacing 1/upsample voxels before the interpolants are built. 1 = the acquisition grid. Above 1 refines toward the continuous field the samples imply; BELOW 1 coarsens, discarding spatial information, which is how the space axis of a convergence study is swept. The coordinate frame is unchanged, so positions, step sizes and lengths stay in native voxel units and runs at different factors are directly comparable. Note the u -> infinity limit is the native-resolution interpolant, not ground-truth anatomy. |

#### `tractography.seeding`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `density` | numeric | `8` | all | Seeds per seeded voxel - honoured exactly. Placed on a deterministic sub-voxel lattice (perfect cubes) or a spread subset of one (other counts), so runs are reproducible. |
| `strategy` | string | `uniform` | all | Seed placement. uniform = deterministic lattice (reproducible); random = jittered. |
| `fa_min` | numeric | `0.05` | all | Minimum FA for a voxel to be seeded. Default 0.05 excludes CSF only. |
| `cl_min` | numeric | `0` | all | Minimum linear shape CL = (lambda_1 - lambda_2)/lambda_1 of the voxel tensor for a voxel to be seeded (nim_seed_cl_mask). 0 = off. A crossing fitted as one tensor has CL near 0, so e.g. 0.15 (the mmf.hold_min of the hold presets) keeps seeds out of crossings. |
| `coherence_min` | numeric | `0` | all | Minimum coherence of the principal direction for a voxel to be seeded (nim_seed_coherence_mask): the largest eigenvalue of the mean dyadic v1*v1' over the 3 x 3 x 3 block, in [1/3, 1] (1 = all neighbours point the same way). 0 = off. |
| `roi` | list | `[]` | all | Restrict seeding to these atlas regions. JHU indices and/or names, freely mixed. Empty = whole brain mask. |
| `roi_dilate` | numeric | `0` | all | Dilate the seed ROI by this many voxels before seeding. |
| `mask_file` | string | `` | all | Seed only in the nonzero voxels of this volume on the dataset grid (2026-12-26; a NIfTI in stored voxel order, as nim_read, or a MAT file with a variable seed_mask or one variable only), intersected with the brain mask and seeding.fa_min as the other strategies; seeding.density seeds per voxel. Before seeding.roi. Empty, the default = no such restriction. For diagnostics, e.g. seeding inside a ground-truth bundle to see whether the tracker can follow it. |

#### `tractography.termination`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `fa_min` | numeric | `0.1` | all | Stop tracking below this FA (algorithm: mmf: a stop with mmf.fa_stop, the default since 2026-12-01; from 2026-11-16 to 2026-11-30 it was not, see docs/MMF_TRACTOGRAPHY.md). (NOT the legacy fa_threshold - see nim_config_retired.) |
| `fa_mode` | string | `absolute` | all | How the FA stop threshold is set. absolute = stop below termination.fa_min (unchanged behaviour). percentile = stop below the termination.fa_percentile-th percentile of THIS scan's FA inside its brain mask, resolved per scan in runTractography before any tracker runs; fa_min is then ignored. Removes scanner-level FA offsets (the same absolute FA cuts different fractions of the brain on different scanners). The resolved value is logged and kept in options.termination_fa, with the configured one in options.termination_fa_config. |
| `fa_percentile` | numeric | `26.3` | all | Percentile of the scan's in-mask FA used as the stop threshold when fa_mode = percentile. Default 26.3 = the median percentile rank of FA 0.10 over the 76 ds000206 scans (the reference protocol), so it keeps the meaning of fa_min = 0.10. |
| `angle_max` | numeric | `225` | all | Maximum turn in DEGREES PER VOXEL OF ARC, i.e. a minimum radius of curvature R = 57.3/angle_max voxels. The default 225 is the classic 45 deg/step evaluated at the default step of 0.2. Step-invariant: the limit for one step is angle_max x the NOMINAL step arc (never the realised chord - that would make the limit method-dependent), so refining the step does not loosen the constraint. CEILING: tangents are sign-aligned because v1 is a line field, so a measured turn never exceeds 90 deg - any angle_max above 90/step is INERT, not merely loose, and 225 goes inert for any step >= 0.4. 0 disables the criterion outright, which is what a control run should use. |
| `max_arc` | numeric | `400` | all | Maximum track arc length in voxels. Step-invariant: max_steps is derived as ceil(max_arc/step). |
| `min_arc` | numeric | `15` | all | Discard tracks shorter than this arc length in voxels. |

#### `tractography.filter`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `include_roi` | list | `[]` | all | Keep only tracks touching these regions (waypoint). |
| `exclude_roi` | list | `[]` | all | Discard tracks touching these regions. |
| `mode` | string | `all` | all | Whether a track must touch ALL include regions or ANY of them. |
| `roi_dilate` | numeric | `0` | all | Dilate the include/exclude masks by this many voxels before testing. |
| `endpoints_in` | list | `[]` | all | Two regions; keep a track only if one END lands in the first and the other END in the second, either way round. This is an ENDPOINT test, not a waypoint test - include_roi asks whether a track passes through a region, this asks where it stops. It is half of how the ISMRM 2015 scorer defines a bundle (head + tail). |
| `contained_in` | list | `[]` | all | Keep a track only if EVERY point lies inside these regions. The other half of the ISMRM bundle definition (all_mask): a streamline that wanders outside the corridor is not that bundle, however it ends. Tracks are kept or dropped whole, never cut. Like every filter.* key this is a SELECTION: tracks.mat still holds the full tractogram (what gets scored) and the selection is saved beside it as roi_selection.mat with the per-criterion drop counts. |
| `any_in` | list | `[]` | all | Keep a track only if it touches these regions in AT LEAST ONE point (the scorer's any_mask). Weaker than include_roi with mode all: one region, one point. |
| `length` | list | `[]` | all | Keep tracks whose total length in MILLIMETRES is within [min max]. Millimetres, not voxels - the scorer measures in RAS mm. |
| `length_x` | list | `[]` | all | Keep tracks whose NET displacement along x is within [min max] mm. Net: a track that doubles back cancels itself out. |
| `length_y` | list | `[]` | all | Keep tracks whose NET displacement along y is within [min max] mm. |
| `length_z` | list | `[]` | all | Keep tracks whose NET displacement along z is within [min max] mm. |
| `length_x_abs` | list | `[]` | all | Keep tracks whose TOTAL travel along x is within [min max] mm. Total: a track that doubles back adds to it. |
| `length_y_abs` | list | `[]` | all | Keep tracks whose TOTAL travel along y is within [min max] mm. |
| `length_z_abs` | list | `[]` | all | Keep tracks whose TOTAL travel along z is within [min max] mm. |

#### `tractography.debug`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `trace` | logical | `false` | hinec, mmf | Record a PER-STEP trace of the tracker: position, direction used, interpolated FA, turn angle, nominal vs realised step arc, sign flips, and termination reason. None of this survives to the saved polyline, which output.arc_step decimates, so it cannot be reconstructed afterwards. Off by default; see nim_track_diagnose. The mmf tracker writes the same record fields (pos, dir, fa, h, chord, turn, flip, n_steps, termination; flip is always false there, the gauge absorbs sign flips) plus drift, reanchored, kappa, s, coasted and confidence, so nim_track_diagnose reads both. |
| `trace_max` | numeric | `200` | hinec, mmf | How many seeds to trace, sampled EVENLY across the seed list (a prefix would be one corner of the volume). 0 traces every seed, which is large: allow roughly max_steps x 12 doubles per seed per direction. |

#### `tractography.output`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `arc_step` | numeric | `0` | all | Resample saved streamlines to this arc-length spacing in voxels. 0 = store every integration step. Decouples file size from step size; integration accuracy is unaffected. |

#### `tractography.csd`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `peaks_file` | string | `` | hinec, stitching | Optional MAT file with peaks [X Y Z P 3], npeaks [X Y Z], and peak_w [X Y Z P] in dataset voxel-axis coordinates. When set, use this deterministic field instead of fitting native CSD. The file must match the dataset grid; no GT or scoring data is needed. |
| `lmax` | numeric | `4` | hinec, stitching | Spherical harmonic order for CSD. Default 4, set from the data rather than convention: with the 32 directions of this acquisition lmax=6 needs 28 coefficients from 32 measurements and the response falls to r_4 = -0.035 against r_0 = 2.73, so deconvolution divides by a near-zero and amplifies noise - its primary FOD peak misses the tensor v1 by 26.6 deg in UNAMBIGUOUS single-fibre voxels, against 6.6 deg at lmax=4. lmax=2 spans exactly the tensor and cannot represent a crossing at all. |
| `super_resolution` | logical | `false` | hinec, stitching | true: when lmax needs more SH coefficients than the data have DW directions (lmax 8 = 45 against the 32 of ISMRM2015), fit the FOD straight to the DW samples with the non-negativity rows making up the difference (super-resolved CSD, Tournier 2007, as MRtrix dwi2fod csd does) instead of lowering lmax to what the directions allow. Added 2026-12-22 to match the order-8 CSD of PTT on ISMRM2015. false keeps every earlier result. |
| `max_peaks` | numeric | `3` | hinec, stitching | Maximum FOD peaks retained per voxel. |
| `peak_thresh` | numeric | `0.2` | hinec, stitching | Minimum FOD peak amplitude as a fraction of the voxel maximum. The old default of 0.5 required a second fibre population to be at least half as strong as the first, which discards ordinary unequal crossings; MRtrix uses 0.1 for the equivalent. Peaks must now also be local maxima of the FOD, so a lower threshold admits genuine fibres rather than points on the shoulder of the first peak. |
| `peak_min_sep` | numeric | `45` | hinec, stitching | Minimum angular separation between FOD peaks (degrees). |
| `n_iter` | numeric | `50` | hinec, stitching | CSD deconvolution iterations. |

#### `tractography.mmf`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `mode` | string | `adaptive` | mmf | How the carried frame relates to the data frame along the tract (advanceFrame 'Mode'). transport = carried by the connection only, the data enter through the curvature and the gauge; reanchor = replaced by the data frame after every step (the direction from the data, the curvature of the step from the transport: the closest relative of streamline tracking, with an arc instead of a chord); adaptive = transport, re-anchored only after a step at whose end the carried e1 has drifted from the data's e1 by mmf.reanchor_tol or more. |
| `reanchor_tol` | numeric | `0.2` | mmf | Drift tolerance of the adaptive mode, radians: the angle between the carried e1 and the data's e1 (modulo sign) at the end of a step at or above which the frame is re-read from the data. 0 re-anchors after every step like mode reanchor; a value above pi never, like transport. The default 0.2 is the tolerance of MMF-4s, the default scheme of algorithm: mmf (see mmf.hold). |
| `gradient_delta` | numeric | `0.001` | mmf | Central-difference step, in voxels, for the derivative of the interpolated principal axis from which the connection (curvature) components are formed. |
| `connection` | string | `nodal` | mmf | How the connection 1-forms are obtained (MMFtractography_notes, Sec. 7). nodal = computed at the voxel nodes from the nodal frames and INTERPOLATED between them with interpolation.method (the scheme of the notes: Computeconnection + interpGLL); derivative = central difference (step gradient_delta) of the principal axis of the interpolated dyadic at every query point (the adapter of 2026-10-20, kept to reproduce its runs). |
| `max_turn` | numeric | `0` | mmf | advanceFrame 'MaxTurn' in radians per step (the notes' default is 0.5). 0 = derive it from termination.angle_max as before (min(angle_max*h, 90) degrees per step; pi when angle_max <= 0). |
| `hold` | string | `march` | mmf | How a tract crosses degenerate data, where the tensor is a crossing fitted as a pancake and its principal axis means nothing (see mmf.hold_min). march = MMF-4s, the default, so that algorithm: mmf alone is MMF-4s (with its defaults hold_k 18 and agree_tol 0.6 since 2026-12-04 and confidence cl_csd since 2026-12-09; MMF-4c is MMF-4s with confidence csd_peaks and follow csd_peaks): the tract coasts through the zone (advanceFrame 'Confidence') on the curvature and the fan-out of its last trusted nodes marched by the flatness law of the connection ('HoldCurvature' 'march'), exact on circles, logarithmic spirals and rays, and turning the curvature by the torsion on a helix. Also accepted: none = no coasting, the tract reads the data, follows the axis of the pancake or stops on angle_max; hold = it coasts on the mean connection of those nodes, held constant. hold and march read nim.eval. Leaving the volume stops a tract inside the zone too; since 2026-11-16 the mask and the FA floor do not (the tract runs on straight through them, as elsewhere). config/mmf_dti_march.yml is the preset; docs/MMF_TRACTOGRAPHY.md has the scores against the ground truth of the ISMRM 2015 phantom. |
| `hold_min` | numeric | `0.2` | mmf | Confidence floor of mmf.hold (advanceFrame 'HoldMin'): a point is degenerate where the linear shape CL = (lambda_1 - lambda_2)/lambda_1 of the voxel tensors, interpolated linearly and eroded by mmf.hold_guard, is below this (and, with the default confidence cl_csd, where the CSD has two or more peaks too: see mmf.confidence). For a single bundle of eigenvalues 1.7, 0.3, 0.3 (CL 0.82) 0.2 is an equal crossing of about 80 degrees and 0.4 of about 70, but CL also falls with the anisotropy of the data, so the floor belongs to the dataset: 0.15 and 0.2 were the best of the floors scored on the ISMRM 2015 phantom, and on tissue of lower anisotropy 0.2 can mark half of the voxels. The tracker reports the share of the tissue voxels below the floor, before the erosion (meta.mmf.zone_fraction), and warns above 40 percent (mmf:holdZone): lower the floor there. |
| `hold_k` | numeric | `18` | mmf | Trusted nodes in the running mean the coast starts from, the buffer (advanceFrame 'HoldK'), a positive integer. 18, the default since 2026-12-04, is the buffer of MMF-4s (with agree_tol 0.6); it was 3 until then, and advanceFrame's own default stays 3. |
| `hold_guard` | numeric | `0.5` | mmf | Erosion radius of the confidence, voxels: its minimum over the point and 14 points at this distance, which keeps the last trusted nodes, whose connection the coast starts from, off the voxels next to the zone. CL is interpolated over the voxels of tissue alone and the minimum reads nothing else, so that neither the edge of the mask nor the FA floor is a zone. A larger guard is a longer coast. |
| `coast_max` | numeric | `Inf` | mmf | Longest coast, voxels of arc (advanceFrame 'CoastMax' = coast_max/step steps): a tract still in the zone after this stops with reason coast. Inf, the default, is no cap: the coast goes on until it leaves the zone, leaves the volume or reaches max_arc. The scores of docs/MMF_TRACTOGRAPHY.md were measured with 12. |
| `agree_tol` | numeric | `0.6` | mmf | Agreement test after a coast, radians (mmf.hold hold or march; advanceFrame 'AgreeTol'; 2026-12-02): a tract coming out of the zone is re-anchored on the data only where the angle between its carried e1 and the data's e1 (modulo sign) is at most this; where it is larger the coast goes on through the trusted data, which are not read (the node is reported as coasted, does not enter the buffer and counts towards coast_max), until a trusted node where they agree. 0.6 (34 degrees), the default since 2026-12-04, is the rule of MMF-4s (with hold_k 18). Inf = no test: a tract leaving the zone is always re-anchored, the default from 2026-12-02 to 2026-12-03 and the behaviour since 2026-11-23; advanceFrame's own default stays Inf. It keeps a tract from being turned by a trusted place inside a crossing whose tensor axis follows the other bundle, or by an arm of the other bundle reached after a coast that bent; unlike the obsolete mmf.exit_tol, which tested the same angle, it stops nothing. 0.5 rad is 29 degrees. meta.mmf.coasted_on_fraction is the share of the steps that coasted on. No effect with hold: none or mode: transport. |
| `follow` | string | `none` | mmf | What a tract follows inside the zone (mmf.hold hold or march; advanceFrame 'Guide'; 2026-12-03). none, the default = nothing: it coasts on its buffer, as before. csd_peaks (with hold march and confidence csd_peaks this is MMF-4c, named on 2026-12-04: the CSD peaks give the zone and the direction in it; config/fibercup_mmf4c.yml, config/mmf_dti_mmf4c.yml) = at every node of the zone the frame is turned onto the CSD peak nearest its heading, when that peak lies within mmf.follow_tol of it, and the step from such a node takes the curvature of the peak field (the turn of the nearest peak over the step) instead of the connection of the buffer, where a peak qualifies at the end of the step too; where no peak qualifies the tract coasts as with none. The peak is the mean, with the trilinear weights, of the nearest peaks of the eight voxels around the point that lie within the tolerance; it is not followed where those voxels hold less than half of the weight of the voxels that have a peak. The peaks that count are those of mmf.peak_ratio, in tissue voxels; with tractography.planar their component across the plane is taken out. A node that follows a peak stays a node of the zone: it is reported as coasted, it does not enter the buffer, and where the tract leaves the zone it is re-anchored on the tensor as after a coast (mmf.agree_tol applies). A step that takes the curvature of the peak field does not count towards mmf.coast_max, and the focus stop of the march is not applied at such a node. meta.mmf.guided_fraction is the share of the steps that end at such a node. The CSD peaks are provisioned by step 2 from tractography.csd.*, as for mmf.confidence csd_peaks. No effect with hold none. |
| `follow_tol` | numeric | `0.6` | mmf | With mmf.follow csd_peaks, radians (advanceFrame 'GuideTol'): the largest angle between the heading and a CSD peak (modulo sign) at which the peak is followed. It has to lie above the scatter of a peak about its fibre and below the angle between two peaks of a voxel (tractography.csd.peak_min_sep, 45 degrees by default), so that a tract never takes the peak of the bundle it crosses for its own. 0.6 rad, the default, is 34 degrees. Values above pi/2 mean the nearest peak whatever its angle. |
| `exit_tol` | numeric | `Inf` | mmf | OBSOLETE since 2026-11-23: accepted, so that existing configs load, and ignored whatever its value (nim_tractography_mmf warns, mmf:obsoleteExitTol, when it is finite). There is no exit test: a tract leaving the zone is always re-anchored on the data, as with the former default Inf, and reason exit no longer occurs; angle_max alone tests the direction there. |
| `exit_delay` | numeric | `0` | mmf | OBSOLETE since 2026-11-23: accepted, so that existing configs load, and ignored whatever its value (nim_tractography_mmf warns, mmf:obsoleteExitDelay, when it is not 0). The coast ends at the first trusted node beyond the zone, where the tract is re-anchored, as with the former default 0. |
| `seed_trusted` | logical | `true` | mmf | Seed only in trusted data (mmf.hold hold or march): true, the default = a seed whose confidence, read as the scheme reads it at a node (CL interpolated over the tissue and eroded by mmf.hold_guard), is below mmf.hold_min is not tracked and is counted in meta.mmf.seeds_skipped as zone (the erosion also skips seeds within about mmf.hold_guard of the zone). Seed where the fibres are coherent: at a seed in the zone the blended data give a wrong curvature and heading, and no grace fixed that in the 2-D crossing tests of the moving-frames suite (2026-11-26). false = track it, starting with the grace of mmf.seed_grace (with seed_grace 0 it coasts straight along the filled axis, the behaviour before 2026-11-16; false was the default on 2026-11-25 only). No effect with hold: none. Since 2026-12-14 mmf.seed_highest_peak (on by default) tracks every seed whatever this key. |
| `seed_follow` | logical | `false` | mmf | Track every seed and let a seed in the zone follow the data (mmf.hold hold or march; advanceFrame 'SeedFollow'; 2026-12-08; optional, default false): true = the seeds in the zone are tracked whatever mmf.seed_trusted, so the scheme starts from the same seeds as MMF-4a, and a tract whose seed is in the zone reads the data like MMF-4a (the connection read, the frame re-anchored as in trusted data) from its seed until its first node whose own confidence is at least mmf.hold_min; from that node on the scheme applies as usual. The nodes read before it do not enter the buffer. Non-tissue stays untrusted. Not with mmf.seed_grace > 0. No effect with hold: none. |
| `seed_highest_peak` | logical | `true` | mmf | MMF-4s from every seed (2026-12-09; the default since 2026-12-14, Sehun: "For MMF-4s, tracking starts even in untrusted zone"), with mmf.hold march and mmf.follow none: every seed is tracked. A seed in trusted data is tracked by MMF-4s as usual. A seed in the zone starts on the largest CSD peak of its voxel and follows, node by node, the largest CSD peak within mmf.follow_tol of its heading until its first node whose confidence is at least mmf.hold_min; from there MMF-4s applies, and a tract that enters the zone again coasts on its buffer (it does not follow peaks: that is MMF-4c). Where no peak lies within mmf.follow_tol it reads the data like MMF-4a. The nodes before the first trusted one do not enter the buffer. Needs the CSD peaks (tractography.csd.*). Ignored with mmf.follow csd_peaks (MMF-4c keeps its own seeds); without CSD peaks only the seeds in trusted data are tracked (warning mmf:noCsdSeeds). Not with mmf.seed_borrow or mmf.seed_grace > 0. false = the seeds in trusted data only (MMF-4s before 2026-12-14). |
| `seed_fill_buffer` | logical | `true` | mmf | The start of a zone seed (2026-12-10; the default since 2026-12-14, Sehun: "It follows the largest peak of CSD until it fills the buffer than propagates according to the buffer's curvature"), with mmf.seed_highest_peak true: a tract from a seed in the zone follows the largest CSD peak (or reads the data) only until its buffer holds mmf.hold_k connections, the followed steps entering the buffer; it then coasts on that buffer, as a tract of the zone, until trusted data, where MMF-4s applies. false = follow the largest peak all the way to trusted data (the version of 2026-12-09). No effect otherwise. |
| `coast_pull` | numeric | `0.25` | mmf | Pull of the coast toward the CSD peaks (2026-12-14, Sehun "implement 1 to MMF-4s"; advanceFrame 'Pull'), with mmf.hold march or hold and mmf.follow none: at every node where the tract coasts on its buffer, where a CSD peak lies within mmf.follow_tol of the heading the heading is turned toward the peak nearest it, this fraction of the way per voxel of arc (1 - (1 - coast_pull)^h per step of h voxels). The coast keeps the buffer's curvature; only the heading is corrected. 0 = the plain coast (before 2026-12-14); 1 = the heading set onto the peak at every node. Not with mmf.follow csd_peaks (MMF-4c follows the peak in the zone already). Without CSD peaks the coast is not pulled (warning mmf:noCsdPull). |
| `seed_peak` | logical | `true` | mmf | Scheme 1 of MMF-4c (2026-12-08): with mmf.seed_follow true and mmf.follow csd_peaks, a seed in the zone starts on the largest CSD peak of its voxel (signed along the tensor axis for each half) and follows the CSD peak nearest its heading until its first trusted node; where no peak lies within mmf.follow_tol it reads the data as with seed_follow alone. No effect otherwise. |
| `seed_borrow` | logical | `false` | mmf | Scheme 3, a trial (2026-12-08; optional, default false: it was the default for some hours on 2026-12-09 and was undone the same day): every seed is tracked in two passes. The seeds in trusted data first; then a seed in the zone takes the heading and curvature of the nearest node of those tracts in its voxel (up to 8 nodes kept per voxel at random), starts with a buffer of that one connection and is tracked as a node of the zone (MMF-4c: following the CSD peak nearest its heading). A seed in the zone without such a node follows the data as with mmf.seed_follow (which seed_borrow turns on). No effect with hold: none. |
| `seed_grace` | numeric | `0` | mmf | Grace at the seed, voxels of arc (mmf.hold hold or march; advanceFrame 'SeedGrace'; 2026-11-25; optional, default 0 = none since 2026-11-26): each half-track reads the data for this arc from its seed whatever the confidence (the connection read, the frame re-anchored as in trusted data, the nodes entering the buffer, without their sigma where their own confidence is below mmf.hold_min), and the scheme applies by the confidence beyond it, so that a seed in the zone (mmf.seed_trusted false) coasts or marches on its own data instead of a straight line. Non-tissue stays untrusted. It applies to every seed. In the 2-D crossing tests of the moving-frames suite 0.25 box was the best of 0, 0.25, 0.5, 1 and 1.5, but worse than seeding in trusted data. No effect with hold: none. |
| `mask_stop` | logical | `true` | mmf | Stop at the mask (algorithm mmf; 2026-11-27): true = each half-track ends at its last node inside the propagation mask (or the brain mask), termination outside_mask. false = it runs on through non-tissue (straight, or on the buffer with mmf.hold) until it leaves the volume or reaches max_arc, the behaviour from 2026-11-16 to 2026-11-26. The FA floor is a stop of its own (mmf.fa_stop). |
| `fa_stop` | logical | `true` | mmf | Stop at the FA floor (algorithm mmf; 2026-12-01): true = each half-track ends at its last node before the first one whose interpolated FA is below termination.fa_min, termination fa, where algorithm hinec stops and where this tracker stopped until 2026-11-16. false = it crosses such stretches inside the mask (straight, or on the buffer with mmf.hold) and goes on in the tissue beyond, the behaviour from 2026-11-16 to 2026-11-30; on ISMRM 2015 that put 35 to 56% of the arc beyond the first node below the floor (F1 0.25 to 0.32 on the same seeds against 0.46 to 0.48 with the stop). |
| `fa_ext` | numeric | `0` | mmf | Reach past the FA floor at the ends (algorithm mmf, with mmf.fa_stop; 2026-12-26, Sehun "Let's try 1, 2, 3": the bundle ends in the cortex are the largest missed share of ISMRM 2015; trial, off by default). The arc in voxels a half-track keeps beyond its last node above termination.fa_min: the tract runs on there as the tracker runs it (in MMF-4s on its buffer, the data below the floor being untrusted), and ends at the last node within this arc whose interpolated FA is at least mmf.fa_ext_min, or at the mask. 0, the default = the stop at the floor. Unlike a lower termination.fa_min it lets no tract on into deep low-FA tissue: past the floor it ends within fa_ext. |
| `fa_ext_min` | numeric | `0` | mmf | With mmf.fa_ext > 0: the lower FA floor that still ends the extension past termination.fa_min (a node below it, or with no finite FA, is the end). 0, the default = only the arc fa_ext and the mask end it. |
| `confidence` | string | `cl_csd` | mmf | The confidence the hold scheme reads (mmf.hold hold or march; 2026-11-27). cl_csd, the default since 2026-12-09 = the zone of MMF-4s, untrusted only where the tensor and the CSD agree: the zone is the overlap of the zone of cl and the zone of csd_peaks, each read as when it is the only confidence (the tracker takes the larger of the two confidences at every point), so a voxel is in it where CL is below mmf.hold_min and the CSD has two or more peaks that count (mmf.peak_ratio), and a seed is tracked when cl or csd_peaks would track it; nim_field provisions the CSD peaks (tractography.csd.*, cached) although the field stays dti. Without the CSD the zone is that of cl: in a voxel without a peak CL decides, and for a dataset whose CSD peaks cannot be had (no diffusion signal to fit them from) the tracker takes cl and says so (warning mmf:noCsd; meta.mmf.confidence is then cl and meta.mmf.confidence_asked cl_csd). cl = the linear shape CL = (lambda_1 - lambda_2)/lambda_1 of the voxel tensors, the tensor alone (the default from 2026-12-04 to 2026-12-09). csd_peaks = the number of CSD FOD peaks: 1 in a voxel with one peak, 0 in a voxel with two or more (a crossing), NaN in a voxel with none (MMF-4c, with mmf.follow csd_peaks); the peaks are provisioned as for cl_csd and must be had. cp (2026-12-16, a trial) = the planar shape of the tensor: 0 in a voxel where CP = (lambda_2 - lambda_3)/lambda_1 is above mmf.cp_thresh (a pancake, as two crossing bundles give) and 1 elsewhere; the zone reads no CSD, and nim_field provisions the CSD peaks only for the zone seeds and the pull of MMF-4s (mmf.seed_highest_peak, mmf.coast_pull; without peaks only the seeds in trusted data are tracked, without the pull). map = the volume in mmf.confidence_file, on the dataset grid (e.g. an oracle map, 1 where the fibres are known to be coherent and 0 where known bundles cross). Each is interpolated and eroded the same way and compared with mmf.hold_min, so with csd_peaks, cp or a 0/1 map any hold_min in (0, 1] gives nearly the same zone. |
| `peak_ratio` | numeric | `0.5` | mmf | With mmf.confidence cl_csd or csd_peaks: a peak counts only when its weight is at least this fraction of the largest peak of the voxel. 0.5, the default since 2026-12-09 (the ratio of every test of the CSD-peak zone since 2026-12-02): a second peak counts when it is at least half the first. 0, the default until then = every peak CSD kept (tractography.csd.peak_thresh, max_peaks). |
| `cp_thresh` | numeric | `0.04` | mmf | With mmf.confidence cp (2026-12-16): a tissue voxel is in the zone where the planar shape CP = (lambda_2 - lambda_3)/lambda_1 of its tensor is above this. 0.04, the default, is the value tried on FiberCup (docs/MMF_TRACTOGRAPHY.md); a higher value keeps only the flattest tensors. No effect with another confidence. |
| `zone_min_cluster` | numeric | `0` | mmf | Cleaning of the zone by cluster size (2026-12-16, Sehun "Give a try for 1"; trial, off by default). With mmf.hold hold or march: the zone voxels (the voxel confidence below mmf.hold_min) are split into clusters of face neighbours, within each plane with tractography.planar, and a cluster of fewer than this many voxels is trusted (its confidence set to 1 in every confidence read), so isolated zone voxels along single bundles no longer start a coast while solid crossings stay. 0 = off. meta.mmf.zone_cleaned_voxels gives the number of voxels made trusted. |
| `confidence_file` | string | `` | mmf | With mmf.confidence map: the confidence volume, a NIfTI (stored voxel order) or a MAT file with a variable confidence, on the dataset grid; NaN = no data. Empty, the default = none (map then fails). |

#### `tractography.stitching`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `fragment_arc` | numeric | `3` | stitching | Total bidirectional fragment arc in voxels; 3 is 6 mm at 2 mm resolution. |
| `min_fragment_arc` | numeric | `1` | stitching | Discard local fragments shorter than this voxel arc before graph assembly. |
| `join` | logical | `true` | stitching | Enable endpoint stitching. False is the fragment-only ablation. |
| `join_radius` | numeric | `1` | stitching | Maximum endpoint gap in voxels. |
| `join_angle` | numeric | `30` | stitching | Maximum endpoint tangent and forward-gap alignment angle, degrees. |
| `bridge_angle` | numeric | `45` | stitching | Maximum bridge tangent disagreement with the local field, degrees. |
| `search` | string | `knn` | stitching | Endpoint search: knn caps before compatibility; forward searches the full forward cone and caps compatible candidates across distance/direction sectors. |
| `neighbors` | numeric | `16` | stitching | Endpoint candidate limit: raw nearest endpoints for knn; compatible sector-balanced endpoints for forward. |
| `curvature_tolerance` | numeric | `0.25` | stitching | Maximum endpoint curvature difference, inverse voxels, applied by the endpoint graph when a per-endpoint curvature/torsion table is supplied to nim_stitch_fragments (the pipeline currently supplies none). |
| `torsion_tolerance` | numeric | `0.5` | stitching | Maximum endpoint torsion difference when curvature is nonzero, inverse voxels; same condition as curvature_tolerance. |
| `max_fragments` | numeric | `200000` | stitching | Fail before generation if seed count times possible peaks exceeds this explicit memory limit. |

### `preprocessing`

| Key | Type | Default | Applies to | Description |
|---|---|---|---|---|
| `run_denoising` | logical | `true` | - | Run denoising before tensor fitting. |
| `denoise_method` | string | `dwidenoise` | - | Denoising backend. Falls back to gaussian when MRtrix3 is absent. |
| `run_motion_correction` | logical | `true` | - | Run motion correction (FSL). |
| `run_eddy` | logical | `true` | - | Run eddy-current correction (FSL). |
| `improve_mask` | logical | `true` | - | Refine the brain mask using FA. |
| `refit_zeroed_tensors` | logical | `true` | - | Give the voxels of the mask that the tensor fit left at zero (DT and eigenvalues 0, FA 0: no tissue to every tracker) their log-linear least-squares tensor with the eigenvalues raised to 1e-7 mm^2/s (nim_dt_refit_zeroed). nim_dt_spd zeroes every voxel whose least-squares tensor has a negative eigenvalue, because the eigenvalue bound of the fit rejects every result of its BFGS fallback (lib/bfgs/vox_dt_bfgs: a tensor 1e6 or more too large, from a wrong scale and a wrong gradient). A voxel whose signals do not determine a tensor stays at zero; where the least-squares tensor has negative eigenvalues, as at the noisy edge of a mask, the floored one is close to linear (FA near 1) and is seeded and trusted like tissue. Applied by main (this key of the pipeline config) after the fit and again before the save (the voxels the improved mask adds), and by runTractography (this key of the tracking config; always without a config) to a dataset made before, in memory. false = leave them all at zero, as before 2026-11-16 (set it in both configs). |
| `mask_file` | string | `` | - | Optional dataset-supplied brain or tracking mask. Empty runs the normal T1/DWI brain extraction stage. |
| `atlas_file` | string | `` | - | Optional external 3-D integer label atlas (.nii/.nii.gz), already aligned to the DWI grid. Overrides atlas_type and bypasses built-in atlas registration. Background is 0; no automatic resampling or registration. |
| `atlas_labels_file` | string | `` | - | Optional UTF-8 TSV with index and name columns for atlas_file. Indices are actual voxel values, without offsets. Empty generates Region_<index> names. Requires atlas_file. |
| `atlas_type` | string | `jhu` | - | Atlas used for parcellation. |
| `bundle_roi_dir` | string | `` | - | Optional directory of bundle masks to use as the parcellation INSTEAD of the atlas, e.g. data/ismrm2015/scoring_data_Renauld2023/ROI. Must contain all_masks/ (containment corridors, which become the labels) and may contain endpoints/ and any_masks/ (gates, addressable by name but not labels). The atlas parcellation is preserved as parcellation_mask_<atlas_type> rather than discarded. Empty = atlas only. Set this when ROIs should be addressed by the names a scorer uses: an atlas label and a bundle of the same name are not the same region. |
| `t1_available` | logical | `false` | - | A T1 volume is present alongside the DWI. |
| `use_t1_registration` | logical | `false` | - | Register T1 to DWI space. |
| `register_to_mni` | logical | `false` | - | Register to MNI space. |
| `dwell_time` | numeric | `0.00058` | - | Field-map (FUGUE) correction: effective echo spacing in SECONDS (time between phase-encode lines). Set it from the acquisition; the default is a generic guess. Displacement in voxels = field[Hz] x dwell_time x phase-encode lines, so a wrong value scales the correction. ISMRM 2015: 0.001. |
| `phase_encoding_dir` | string | `y` | - | Field-map (FUGUE) correction: phase-encoding axis and polarity (FUGUE --unwarpdir). ISMRM 2015: y (checked against GT: y- makes the distortion worse). |
| `fieldmap_units` | string | `auto` | - | Units of the field map file. auto = from the file name (fmap_Hz / RadPerSec). Hz maps are converted to rad/s, which is what FUGUE expects. |

## Migrating from the old flat config

Old configs still load; each superseded key produces a deprecation warning
naming its replacement.

| Old key | Replacement |
|---|---|
| `act_enabled` | `tractography.act` |
| `integrator` | `tractography.integrator.method` |
| `step_size` | `tractography.integrator.step` |
| `rkf_tolerance` | `tractography.integrator.tolerance` |
| `rkf_tol` | `tractography.integrator.tolerance` |
| `step_min` | `tractography.integrator.step_min` |
| `step_max` | `tractography.integrator.step_max` |
| `rkf_safety` | `tractography.integrator.safety` |
| `adaptive_step` | `tractography.integrator.adaptive` |
| `interp_method` | `tractography.interpolation.method` |
| `seed_density` | `tractography.seeding.density` |
| `seed_strategy` | `tractography.seeding.strategy` |
| `seed_fa_threshold` | `tractography.seeding.fa_min` |
| `termination_fa` | `tractography.termination.fa_min` |
| `min_length` | `tractography.termination.min_arc` |
| `csd_peaks_file` | `tractography.csd.peaks_file` |
| `csd_lmax` | `tractography.csd.lmax` |
| `csd_super_resolution` | `tractography.csd.super_resolution` |
| `csd_max_peaks` | `tractography.csd.max_peaks` |
| `csd_peak_thresh` | `tractography.csd.peak_thresh` |
| `csd_peak_min_sep` | `tractography.csd.peak_min_sep` |
| `enable_diagnostics` | `tractography.diagnostics` |
| `integration_order: 1\|2\|4\|5` | `integrator.method: euler\|rk2\|rk4\|rkf45` |
| `max_steps` | `termination.max_arc` (converted as `max_steps x step`) |

`integration_order` was a **method selector wearing a numeric-order name**:
the value `5` selected RKF45. That value was not wrong numerically - the
implementation uses Dormand-Prince coefficients and advances on the 5th-order
solution, using the embedded 4th-order one only for error control - but a
method selector should not be spelled as a number. `integrator.method` names
the method instead.

`max_steps` counted integration steps, so halving the step size silently
halved how far a track could travel. `termination.max_arc` is an arc length
in voxels and is step-invariant; `max_steps` is now derived as
`ceil(max_arc / step)`.

## Retired keys

These were accepted by the old loader but read by no tracker. They are
ignored with a warning rather than silently accepted.

| Key | Why it is gone |
|---|---|
| `gate_power` | Never read by any tracker. Defaulted and validated by the old loader but had no effect. |
| `crossing_cp` | Never read by any tracker. |
| `curv_beta` | Never read by any tracker. |
| `crossing_detect` | Never read by any tracker. |
| `swing_ratio_max` | Never read by any tracker. |
| `transport_gate` | Never read by any tracker. |
| `transport_strength` | Never read by any tracker. |
| `bishop_eps` | Referenced only in a comment; no tracker reads it as an option. |
| `frame_sel_power` | Removed with the alignment-weighted denoise it controlled. Same mechanism as the retired sel_power: a free exponent with no principled value. Measured against ground-truth curvature it also did nothing - correlation 0.217 to 0.239 across sel 0 to 64, while every setting suppressed curvature ~17x below the true 0.1538/vox. |
| `fa_threshold` | Functionally dead: printed by hinec/standard, and only a seed-mask fallback in the removed trackers that never fired because runTractography always supplies a seed mask. Use termination.fa_min to stop tracking, or seeding.fa_min to restrict seeding. NOTE: in 5 of the 12 original configs fa_threshold and termination_fa held DIFFERENT values, so they were never interchangeable. |
| `order` | Legacy backward-compatibility key, read by no tracker as an option. |
| `sel_power` | Removed. HINEC is now pure interpolation + integration. It biased interpolation toward the incoming direction (weight = alignment^sel_power), which has no justification for DTI (one eigenvector per voxel, nothing to disambiguate) and made the ODE direction-dependent. For CSD, nearest-peak selection is retained because it is structural, but the alignment exponent is gone. |
