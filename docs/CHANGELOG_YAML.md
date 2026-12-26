# YAML Configuration Changelog

## 2026-12-16 - `mmf.zone_min_cluster` and `mmf.confidence: cp` with `mmf.cp_thresh` (trials, off by default)

- Sehun, 2026-12-16: "Give a try for 1. Show the confidence zone before and after it.",
  "Try Planar coefficient CP and Mode of anisotropy for FiberCup test geometry.", "Run
  MMF-4s for CP above 0.04 for clusters of 5+, 10+, 20+ at Lenovo.", "Sure update hinec
  accordingly and push it to github." The defaults of MMF-4s do not change.
- New key `tractography.mmf.zone_min_cluster` (default `0` = off): the zone voxels are
  split into clusters of face neighbours (within each plane with `tractography.planar`),
  and a cluster of fewer voxels is trusted. `meta.mmf.zone_cleaned_voxels` gives the
  number of voxels made trusted.
- New value `cp` of `tractography.mmf.confidence`, with the new key
  `tractography.mmf.cp_thresh` (default `0.04`, range 0 to 1): the zone is where the
  planar shape of the tensor, CP = (lambda_2 - lambda_3)/lambda_1, is above the
  threshold. The zone reads no CSD; `nim_field` provisions the CSD peaks for the zone
  seeds and the pull of MMF-4s (`seed_highest_peak`, `coast_pull`) where either is on.
  `meta.mmf.cp_thresh` records the threshold.
- The zones on FiberCup are in `docs/MMF_TRACTOGRAPHY.md`.

## 2026-12-16 - `mmf.peak_ratio` stays 0.5 (tested 0.6, 0.7, 0.8)

- Sehun, 2026-12-16: "Yes, let's keep 0.5 for all schemes." No key changes. A stricter
  second-peak ratio shrinks the zone but turns FiberCup NC into IC (lower X); results in
  `docs/MMF_TRACTOGRAPHY.md`.

## 2026-12-15 - MMF-4s is the scheme of 2026-12-14 only

- Sehun, 2026-12-15: "Let's MMF-4s new as the default MMF-4s. No other MMF-4s." No key
  changes: the defaults of 2026-12-14 (`seed_highest_peak`, `seed_fill_buffer`,
  `coast_pull` 0.25) are MMF-4s. The switches that turn them off stay, as variants that
  are no longer called MMF-4s. FiberCup results of 2026-12-14 in `config/fibercup_mmf4s.yml`
  and `docs/MMF_TRACTOGRAPHY.md`.

## 2026-12-14 - `mmf.coast_pull`: the coast of MMF-4s pulled toward the CSD peaks (default 0.25)

- Sehun, 2026-12-14: "Let's implement 1 to MMF-4s." (option 1 against tracts that leave
  their bundle sideways during a coast: correct the coast with the nearest CSD peak).
- New key `tractography.mmf.coast_pull` (default `0.25`, range 0 to 1): at every node where
  the tract coasts on its buffer, where a CSD peak lies within `follow_tol` (0.6 rad) of the
  heading, the heading turns toward the peak nearest it, this fraction of the way per voxel
  of arc (`1 - (1 - coast_pull)^h` per step). The buffer's curvature is kept. `0` = the plain
  coast. No effect with `follow: csd_peaks` (MMF-4c) or `hold: none` (MMF-4a); without CSD
  peaks the coast is not pulled (warning `mmf:noCsdPull`). `meta.mmf.pulled_fraction`
  gives the share of the steps that were pulled.

## 2026-12-14 - MMF-4s tracks every seed: `mmf.seed_highest_peak` and `mmf.seed_fill_buffer` on by default

- Sehun, 2026-12-14: "For MMF-4s, tracking starts even in untrusted zone. It follows the
  largest peak of CSD until it fills the buffer than propagates according to the buffer's
  curvature".
- New keys of `tractography.mmf` (2026-12-09 and 12-10, trials), now
  `true` by default:
  - `seed_highest_peak`: every seed is tracked. A seed in trusted data is tracked by
    MMF-4s as before. A seed in the zone starts on the largest CSD peak of its voxel and
    follows the largest CSD peak within `follow_tol` of its heading (reading the data
    where none lies within).
  - `seed_fill_buffer`: that follow lasts only until the buffer holds `hold_k`
    connections (the followed steps enter it); the tract then propagates on the buffer's
    curvature (coasts) until trusted data, where MMF-4s applies as usual.
- `seed_highest_peak: false` gives the MMF-4s of before (seeds in trusted data only);
  `seed_fill_buffer: false` the 2026-12-09 version (follow the peak to trusted data).
- Ignored with `follow: csd_peaks` (MMF-4c keeps its seeds). Without CSD peaks only the
  seeds in trusted data are tracked, with warning `mmf:noCsdSeeds`. With `seed_borrow` or
  `seed_grace` > 0 set `seed_highest_peak: false`. `hold: none` (MMF-4a) is unchanged.
- FiberCup, all 99 396 seeds (2026-12-10): VC 9.6%, IC 3.0%, NC 87.4%, VB 7, IB 37,
  overall 1.26 (seeds in trusted data only: 39 748 tracts, 16.0 / 3.2 / 80.8, 1.17).

## 2026-12-09 - `mmf.seed_follow`, `mmf.seed_peak` (scheme 1) and `mmf.seed_borrow` (scheme 3): tracking every seed, all optional

- New keys of `tractography.mmf` (2026-12-08), read with `hold: hold` or `march`:
  - `seed_follow` (default `false`): every seed is tracked whatever `seed_trusted`; a
    tract seeded in the zone reads the data like MMF-4a until its first node with
    confidence at least `hold_min`, and the scheme applies from there (the nodes read
    before it do not enter the buffer).
  - `seed_peak` (default `true`; scheme 1): with `seed_follow` and `follow: csd_peaks`
    (MMF-4c) such a seed starts on the largest CSD peak of its voxel and follows the peak
    nearest its heading until trusted data, reading the data where no peak lies within
    `follow_tol`.
  - `seed_borrow` (default `false`; scheme 3, a trial; it turns `seed_follow` on): two passes. The seeds
    in trusted data first; then a seed in the zone takes the heading and the curvature
    of the nearest node of those tracts in its voxel (up to 8 nodes kept per voxel),
    starts with a buffer of that one connection and is tracked as a node of the zone. A
    seed in the zone without such a node follows the data as with `seed_follow`.
- Nothing changes without these keys: the defaults track only the seeds in trusted data
  (`seed_trusted: true`), as since 2026-11-26. `seed_borrow` was the default for some
  hours on 2026-12-09 and was undone the same day. `seed_grace` > 0 goes with neither
  `seed_follow` nor `seed_borrow`. `hold: none` (MMF-4a) is unchanged.
- FiberCup, all 99 396 seeds (2026-12-08), with `seed_borrow`: MMF-4c VC 16.0%, IC 3.5%, NC 80.5%, overall
  1.16 (scheme 1: 15.7 / 3.9 / 80.4 / 1.17; valid seeds only: 22.8 / 2.8 / 74.3 / 1.07);
  MMF-4s 8.9 / 0.8 / 90.3 / 1.28 (valid seeds only: 11.5 / 0.3 / 88.2 / 1.25).

## 2026-12-09 - the combined zone is the default of MMF-4s: `mmf.confidence` `cl_csd`, `mmf.peak_ratio` 0.5

- Decided on 2026-12-09, after the FiberCup test of that day: the confidence zone of
  MMF-4s is the combined zone, for every dataset. The schema default of
  `tractography.mmf.confidence` is now `cl_csd` (it was `cl` since 2026-12-04) and that
  of `tractography.mmf.peak_ratio` is 0.5 (it was 0), the ratio of every test of the
  CSD-peak zone since 2026-12-02. So `algorithm: mmf` alone, `config/mmf_dti_march.yml`
  and `config/fibercup_mmf4s.yml` run MMF-4s with a zone where the tensor CL is below
  `hold_min` 0.2 AND the CSD has two or more peaks that count. The buffer (18 nodes), the
  re-anchor rule (0.6 rad) and `hold_min` 0.2 are unchanged. In the zone MMF-4s still
  coasts on its buffer and never follows a peak (that is MMF-4c).
- **What changes for a run.** MMF-4s now needs the CSD peaks: step 2 (`nim_field`) fits
  them from `tractography.csd.*` and caches them beside the nim, as it does for MMF-4c
  (about two minutes, once, on ISMRM 2015). MMF-4s is no longer a scheme that reads the
  tensor alone: the tensor still gives every direction it takes, and the CSD only says
  where the tensor is not to be trusted. The zone of 2026-12-04 to 2026-12-09 is
  `--set mmf.confidence=cl`.
- **Without CSD the zone is that of CL.** For a dataset whose CSD peaks cannot be had (no
  diffusion signal in the nim to fit them from, or the fit fails) `nim_field` prints the
  reason and goes on, and the tracker takes `mmf.confidence cl` with the warning
  `mmf:noCsd`; `meta.mmf.confidence` is then `cl` and the new `meta.mmf.confidence_asked`
  is `cl_csd`. A voxel without a peak, in a dataset that has peaks, is decided by CL.
  `csd_peaks` (MMF-4c) must still have the peaks, and a `csd.peaks_file` that is missing
  or invalid stays an error.
- `config/fibercup_mmf4s.yml` sets `mmf.confidence: cl_csd` (it had `cl` since
  2026-12-05) and gives the options of the FiberCup run of 2026-12-09 (`fibercup_mmf4s
  --set mmf.confidence=cl_csd` at 8879139). On the 39 748 seeds it tracks: VC 16.0%, IC
  3.2%, NC 80.8%, overall 1.17, all 7 bundles; RK4 on the same seeds 17.7 / 19.9 / 62.3,
  1.05, and MMF-4a 17.1 / 17.7 / 65.2, 1.07; MMF-4s with the CL zone (12 066 seeds) 11.5
  / 0.3 / 88.2, 1.25 (`docs/MMF_TRACTOGRAPHY.md`, "The combined zone of MMF-4s"). ISMRM
  2015 has not been run with the combined zone.
- The test fixtures pin `confidence: cl` and `peak_ratio: 0`, the defaults their tests
  were written for. New unit tests: `withoutCsdPeaksTheCombinedZoneIsTheZoneOfCl` and
  `theFieldStepDoesNotRefuseADatasetWithoutCsd`.

## 2026-12-09 - `mmf.confidence: cl_csd`, the overlap of the zones of CL and of the CSD peaks

- A new value of `tractography.mmf.confidence`, added off by default (it is the default
  since later that day, see the entry above). A point is untrusted only where the tensor CL is below `mmf.hold_min` AND the
  CSD has two or more peaks that count (`mmf.peak_ratio`): the zone is the overlap of
  the zone of `cl` and the zone of `csd_peaks`, each read exactly as when it is the
  only confidence (interpolated and eroded on its own; the tracker takes the larger of
  the two confidences at every point). So a seed is tracked when `cl` or `csd_peaks`
  would track it, and a tract coasts only where it would coast with both. Where the CSD
  has no peak CL decides; where there is no tensor there is no data, so the point is in
  the zone, as since 2026-11-24. The CSD peaks are provisioned as for `csd_peaks`. Try
  it on FiberCup with `fibercup_mmf4s --set mmf.confidence=cl_csd`.
- On FiberCup (hold_min 0.2, peak_ratio 0.5) the overlap is 51% of the tissue voxels,
  against 76% for CL and 52% for the CSD peaks: CL below 0.2 nearly contains the CSD
  zone, so the overlap is almost the CSD zone. It covers 67% of the exact crossing map
  (CL 87%, CSD 70%).

## 2026-12-05 - `config/fibercup_mmf4s.yml`: MMF-4s with the zone of the tensor CL

- By the definitions of 2026-12-04 MMF-4s reads the tensor alone and only MMF-4c reads
  the CSD. `config/fibercup_mmf4s.yml` now sets `mmf.confidence: cl`; it had
  `csd_peaks`, the FiberCup setting of 2026-12-03. Every other key is unchanged, and
  `mmf.peak_ratio` 0.5 and `tractography.csd.*` stay for the CSD-peak zone and for
  MMF-4c. The setting of 2026-12-03 is `fibercup_mmf4s --set mmf.confidence=csd_peaks`.
  The config gives the options of the FiberCup run of 2026-12-05 (`fibercup_mmf4s --set
  mmf.confidence=cl` at 0ad54d6).
- `config/fibercup_mmf4c.yml` keeps its keys (only its comments change); it is now
  `fibercup_mmf4s` with `mmf.confidence: csd_peaks` and `mmf.follow: csd_peaks` (the unit test
  `theFiberCupConfigOfMmf4cIsMmf4sWithFollow` is now
  `theFiberCupConfigOfMmf4cIsMmf4sWithTheCsdPeaks`).
- What changes: `fibercup_mmf4s` with no `--set` now tracks only the seeds that CL
  trusts. On this phantom CL is below 0.2 in 76% of the tissue, the tracker warns that
  the zone is then the tissue rather than its crossings, and the run tracks 12 066 of
  the 100 499 seeds and leaves 88% of its tracts without a connection
  (`docs/MMF_TRACTOGRAPHY.md`, "MMF-4s with the CL zone on FiberCup"). The results of
  the definitions on ISMRM 2015 are in "MMF-4c and MMF-4s on ISMRM 2015" there (mean
  F1: MMF-4c 0.500, MMF-4a 0.482, MMF-4s 0.473, RK4 0.417).

## 2026-12-04 - MMF-4s reads the tensor alone: `mmf.hold_k` 18 and `mmf.agree_tol` 0.6 are the defaults; `config/mmf_dti_mmf4c.yml`

- The definitions of 2026-12-04: **MMF-4s** is the march (`hold: march`) through the
  zone of the tensor CL (`confidence: cl`, `hold_min` 0.2) with a buffer of 18 trusted
  nodes, re-anchored after a coast only where the tensor axis lies within 0.6 rad of the
  heading; **MMF-4c** is MMF-4s whose zone and whose direction in the zone come from the
  CSD peaks (`confidence: csd_peaks`, `follow: csd_peaks`). Only MMF-4c reads the CSD.
- Schema defaults: `tractography.mmf.hold_k` 3 -> **18**, `tractography.mmf.agree_tol`
  `Inf` -> **0.6** (radians, 34 degrees). The tracker's own fallbacks follow
  (`nim_tractography_mmf`); `advanceFrame` keeps its own defaults (`'HoldK'` 3,
  `'AgreeTol'` `Inf`). `confidence` stays `cl`, `hold_min` 0.2, `follow` `none`. So
  `algorithm: mmf` alone and `config/mmf_dti_march.yml` run MMF-4s as defined.
- What changes: a config that sets neither key now runs with 18 nodes and the rule at
  0.6 rad. With `hold: none` (MMF-4a) and with `algorithm: hinec` (RK4) nothing changes,
  since neither reads the two keys. `config/fibercup_mmf4s.yml` and
  `config/fibercup_mmf4c.yml` set both and give the same options as before. To run the
  scheme as it was until 2026-12-03: `--set mmf.hold_k=3 --set mmf.agree_tol=inf`.
- New config `config/mmf_dti_mmf4c.yml`: MMF-4c on brain data, `config/mmf_dti_march.yml`
  with `mmf.confidence: csd_peaks`, `mmf.peak_ratio` 0.5 and `mmf.follow: csd_peaks`
  (unit test `theMmf4cPresetIsMmfDtiMarchWithTheCsdPeaks`).
- The log names MMF-4c only when the zone is that of the CSD peaks too. The test
  fixtures `mmf_dti_4a.yml` and `mmf_dti_4h.yml` pin `hold_k` 3 and `agree_tol` inf, the
  values the tests of the tracker were written for; `theDefaultsOfMmfAreMmf4s` checks
  the new defaults.

## 2026-12-04 - `mmf.follow`: MMF-4c, in the zone a tract follows the nearest CSD peak; `config/fibercup_mmf4c.yml`

- New keys `tractography.mmf.follow` (`none`, the default, or `csd_peaks`; flat option
  `mmf_follow`; advanceFrame `'Guide'`) and `tractography.mmf.follow_tol` (radians,
  default 0.6; `mmf_follow_tol`; `'GuideTol'`), read by `algorithm: mmf` with `mmf.hold`
  `hold` or `march`. `hold: march` with `follow: csd_peaks` is **MMF-4c**, named on
  2026-12-04; with `follow: none` it is MMF-4s as before. With `csd_peaks`, at every
  node of the zone the frame is turned onto the CSD peak nearest the heading where one
  lies within `follow_tol` of it, and the step from such a node takes the curvature of
  the peak field instead of the connection of the buffer; where no peak qualifies the
  tract coasts as before. The peak at a point is the mean, with the trilinear weights,
  of the nearest peaks of the eight voxels around it that lie within the tolerance (not
  used where they hold less than half of the weight of the voxels that have a peak).
  The peaks that count are those of `mmf.peak_ratio`, and with `tractography.planar`
  their component across the plane is removed. A node that follows a peak stays a node
  of the zone: coasted, not in the buffer, and re-anchored on the tensor where the
  tract leaves the zone. Step 2 provisions the CSD peaks from `tractography.csd.*`, as
  for `mmf.confidence: csd_peaks`.
- New config `config/fibercup_mmf4c.yml`: `config/fibercup_mmf4s.yml` with
  `mmf.follow: csd_peaks` (and `follow_tol` 0.6 written out). It gives the same flat
  options as `fibercup_mmf4s` with `--set mmf.follow=csd_peaks`, which is how the test
  of 2026-12-04 ran MMF-4c (unit test `theFiberCupConfigOfMmf4cIsMmf4sWithFollow`).
  `config/fibercup_mmf4s.yml` is unchanged.
- No behaviour change by default: `follow` stays `none`. Checked in GNU Octave on 368
  seeds of the FiberCup setting (every node of every tract is the same as before the
  change), and in MATLAB by the test of 2026-12-04, where RK4, MMF-4a and MMF-4s repeat
  their runs of 2026-12-02 and 2026-12-03 point for point.
- `meta.mmf` gains `follow`, `follow_tol` and `guided_fraction` (the share of the steps
  that end at a node that followed a peak), the trace gains `guided` per node, and the
  log names the option, and MMF-4c when `hold` is `march`.
- Why: on FiberCup (2026-12-03) most of the tracts that RK4 connects wrongly end
  without a connection in MMF-4s, during a coast at the side wall of the phantom near
  a crossing. A coast that starts from the mean heading of its buffer was tested that
  day and did not help (it is not in HINEC). This remedy was adopted on 2026-12-04: a
  tract reads the CSD peaks where the tensor cannot be read.
- FiberCup, 2026-12-04, HINEC de577b1, 49 seeds per voxel, on the 39 383 seeds that
  MMF-4s and MMF-4c track (NC, IC, VC, overall): RK4 62.1%, 20.0%, 17.9%, 1.05; MMF-4a
  65.0%, 17.8%, 17.2%, 1.07; MMF-4s 81.6%, 2.6%, 15.8%, 1.17; MMF-4c 74.3%, 2.8%,
  22.8%, 1.07. With `follow_tol` 0.4: 77.8%, 4.1%, 18.0%, 1.13; with 0.8: 70.4%, 5.2%,
  24.4%, 1.03 (626 more valid tracts than 0.6 and 938 more invalid connections). The
  default 0.6 is kept. See docs/MMF_TRACTOGRAPHY.md, "MMF-4c on FiberCup".
- 42.3% of the steps of MMF-4c on FiberCup follow a CSD peak: it reads an input that
  RK4 and MMF-4a do not. Not run on brain data.

## 2026-12-03 - `config/fibercup_mmf4s.yml`: the FiberCup setting of MMF-4s

- New config `config/fibercup_mmf4s.yml`, the scored config of the FiberCup phantom for
  `run_tractography.sh`: `algorithm: mmf` with `mmf.confidence: csd_peaks`,
  `mmf.peak_ratio` 0.5, `mmf.hold_min` 0.2, `mmf.hold_k` 18 and `mmf.agree_tol` 0.6, in
  the plane (`planar: xy`), with the protocol of the comparison (`seeding.density` 49,
  `termination.fa_min` 0.03, `min_arc` 0, `angle_max` 0). It gives the same flat options
  as `config/fibercup.yml` with the twelve `--set` values of the run it records
  (`k18_ag06_h0_2` of 2026-12-03), so that run needs no `--set` any more:
  `./bin/run_tractography.sh fibercup_mmf4s --source data/fibercup/hinec_pipeline/fibercup.mat`.
- No schema change and no change of a default: `mmf.hold_k` 3, `mmf.agree_tol` `Inf`
  and `mmf.confidence` `cl` stay, and `config/fibercup.yml` keeps its tractography block
  (RK4 and MMF-4a, the baselines of the comparison, run from it with the `--set` lines
  in the header of the new config).
- Why: the setting decided on 2026-12-03 from the FiberCup tests of 2026-11-27 to
  2026-12-03. `hold_min` 0.2 is the one confidence floor kept (0.1 was run beside it
  until then). Scores: docs/MMF_TRACTOGRAPHY.md, "The FiberCup setting".

## 2026-12-02 - `mmf.agree_tol`: after a coast, re-anchor only where the data agree with the heading

- New key `tractography.mmf.agree_tol` (numeric, radians, default `Inf` = off; flat
  option `mmf_agree_tol`; advanceFrame `'AgreeTol'`), read by `algorithm: mmf` with
  `mmf.hold` `hold` or `march`: a tract coming out of the zone is re-anchored on the
  data only where the angle between its carried `e1` and the data's `e1` (modulo
  sign) is at most `agree_tol`. Where it is larger the coast goes on through the
  trusted data: the frame is not re-anchored, the data are not read, the node is
  reported as coasted, does not enter the buffer and counts towards `coast_max`, and
  the next trusted node is tested again.
- No behaviour change by default: with `Inf` a tract leaving the zone is always
  re-anchored, as since 2026-11-23. The angle is the one the obsolete `mmf.exit_tol`
  tested, but `exit_tol` stopped the tract (`exit`); `agree_tol` stops nothing.
- Why: with `mmf.confidence: csd_peaks` on FiberCup (2026-12-02) most tracts of bundle
  2 turned onto bundles 5 to 7 in the lower crossing because they were re-anchored on
  a tensor axis that follows those bundles, at trusted one-peak voxels inside the
  crossing (55 to 59 % of the turns) or in an arm of bundles 5 to 7 after a coast that
  had bent (35 to 37 %).
- `meta.mmf` gains `agree_tol` and `coasted_on_fraction` (the share of the steps that
  coasted on at a trusted node; they count in `coasted_fraction` too). The log names
  the tolerance and the share. Not measured on brain data; set `coast_max` with it
  there.

## 2026-12-01 - `planar`: tracking in a plane, on for FiberCup

- New key `tractography.planar` (`none`, the default, `xy`, `xz` or `yz`; flat option
  `planar`), applied in step 2 (`nim_field`) for every algorithm with `field: dti`:
  the principal eigenvector of every voxel loses its component along the normal of
  that plane of the voxel axes (the third axis, across the slices, for `xy`) and is
  brought back to unit length. Every tracker reads `nim.evec(:,:,:,:,1)`, so a tract
  keeps the coordinate of its seed along that axis. The in-plane direction of each
  voxel is unchanged; the eigenvalues, FA, the masks, the seeds, the second and third
  eigenvectors and the confidence of `mmf.hold` are left as they are. An axis along
  the normal takes the in-plane part of the second eigenvector. `field: csd` with a
  plane is rejected (`nim_field:planarField`).
- `algorithm: mmf` reads the key as well: with a plane its connection has no derivative
  along the normal. A step in the data does not need that (it takes the connection along
  `e1`, which lies in the plane), but the coast of `mmf.hold` marches the held curvature
  with the transverse block `B_pq = e_p . d e1/d e_q`, and the change of the in-plane
  direction from slice to slice turned an in-plane curvature out of the plane: in the
  first FiberCup runs in the plane (2026-12-01) 5 to 13 % of the tracts of MMF-4s still
  moved by more than half a voxel in height and 1 to 3 % of its half-tracks still ended
  at the top or bottom of the tissue. Without that derivative the march is
  the planar one of the suite at the height of the tract, and a tract keeps the
  coordinate of its seed along the normal in a coast too. `track_meta.mmf.planar`
  records the plane.
- For a flat phantom only, where the fibres lie in the plane and that component is
  noise. On FiberCup (three slices of tissue between two empty ones) the axis tilts out
  of the plane by a median of 4 degrees (rms 8), at random from voxel to voxel, and in
  the runs of 2026-11-27/30 30 to 46 % of the `algorithm: mmf` tracts and 24 % of the
  `algorithm: hinec` tracts left the tissue through its top or bottom before they
  reached an end region (no connection). Seeds of the middle slice gave 12 to 19 %
  valid tracts against 8 to 12 % for all seeds.
- **Behaviour change for `config/fibercup.yml`**, which now sets `planar: xy`: every
  FiberCup run through it tracks in the plane of the phantom, whatever the algorithm.
  `--set planar=none` restores the three-dimensional tracking of the earlier runs.
  No other shipped config sets it.

## 2026-12-01 - `mmf.fa_stop`: MMF tracts stop at the FA floor again

- New key `tractography.mmf.fa_stop` (logical, default `true`; flat option
  `mmf_fa_stop`), read by `algorithm: mmf`: each half-track ends at its last node
  before the first one whose interpolated FA is below `termination.fa_min` (or not
  finite), termination `fa`. `meta.mmf` gains `fa_stop`.
- **Behaviour change** for every `algorithm: mmf` run: from 2026-11-16 to 2026-11-30
  a tract crossed stretches below the FA floor inside the mask (straight, or on the
  buffer with `mmf.hold`) and went on in the tissue beyond, where `algorithm: hinec`
  stops. On ISMRM 2015 (2026-12-01) 35 to 56 % of the arc of the MMF tracts lay beyond
  the first node below the floor; cut there, the same tracts score F1 0.46 to 0.48
  on the same seeds instead of 0.25 to 0.32 (`algorithm: hinec`: 0.41 to 0.42). The
  tracking is causal, so a stopped track is the start of the free one.
  `fa_stop: false` restores the tracker of 2026-11-27 to 2026-11-30.

## 2026-11-27 - `mmf.confidence: map`: the hold confidence from a given volume

- `tractography.mmf.confidence` accepts `map`, and the new key
  `tractography.mmf.confidence_file` (string, default empty; flat option
  `mmf_confidence_file`) names the volume: a NIfTI (stored voxel order) or a MAT file
  with a variable `confidence`, on the dataset grid. It is used as the confidence as
  CL is (NaN outside the tissue, interpolated, eroded, compared with
  `mmf.hold_min`). Meant for an oracle test, e.g. the FiberCup ground-truth bundles
  giving 0 only where two of them cross. `meta.mmf` gains `confidence_file`.
- No behaviour change: `cl` stays the default.

## 2026-11-27 - `mmf.confidence`: the hold confidence from the number of CSD peaks

- New keys `tractography.mmf.confidence` (`cl`, the default, or `csd_peaks`; flat
  option `mmf_confidence`) and `tractography.mmf.peak_ratio` (numeric in [0, 1],
  default `0`; `mmf_peak_ratio`), read by `algorithm: mmf` with `mmf.hold` `hold` or
  `march`. With `csd_peaks` the confidence is 1 in a voxel with one CSD peak, 0 with
  two or more and NaN with none; a peak counts only when its weight is at least
  `peak_ratio` times the largest (0 = every peak). `nim_field` provisions the CSD
  peaks (`tractography.csd.*`, the same cache as `field: csd`) while the tracked
  field stays dti. `meta.mmf` gains `confidence` and `peak_ratio`.
- No behaviour change: `cl` is the default.

## 2026-11-27 - `mmf.mask_stop`: MMF tracts stop at the mask again

- New key `tractography.mmf.mask_stop` (logical, default `true`; flat option
  `mmf_mask_stop`), read by `algorithm: mmf`: each half-track ends at its last node
  inside the propagation mask (or the brain mask), termination `outside_mask`.
  `meta.mmf` gains `mask_stop`.
- **Behaviour change** for every `algorithm: mmf` run: from 2026-11-16 to 2026-11-26
  a tract that left the mask ran on through non-tissue (straight, or on the buffer
  with `mmf.hold`) to the face of the volume, so that its ends lay outside every
  bundle (ISMRM 2015, 2026-11-26: MMF-4a F1 0). The tracking is causal, so a stopped
  track is the start of the free one. `mask_stop: false` restores the 2026-11-26
  tracker. The FA floor is still no stop inside the mask (until `mmf.fa_stop`,
  2026-12-01).

## 2026-11-26 - `mmf.seed_grace`: an optional grace at the seed; seeds stay in trusted data

- New key `tractography.mmf.seed_grace` (numeric, voxels of arc, default `0` = none;
  flat option name `mmf_seed_grace`), read by `algorithm: mmf` with `mmf.hold` `hold`
  or `march`: each half-track reads the data for this arc from its seed whatever the
  confidence (advanceFrame's new option `'SeedGrace'`), so that the nodes there fill
  the buffer, and the scheme applies by the confidence beyond it. A grace node whose
  own confidence is below `hold_min` gives the buffer its connection but no sigma.
  Non-tissue stays untrusted. `meta.mmf` gains `seed_grace`. It matters mainly with
  `mmf.seed_trusted: false`, where it lets a seed in the zone start from its own
  data instead of coasting straight.
- `tractography.mmf.seed_trusted` stays `true` by default: a seed in the zone is not
  tracked. On the moving-frames test suite's crossing cases no remedy for seeds in
  the zone (a grace of 0.25 to 1.5 box, following the data until the first trusted
  node, a pointwise confidence along the seed walls) matched seeding in trusted data,
  since the blended data at such a seed give a wrong curvature and heading. The
  suite's crossing drivers re-seed in trusted data by default again (2026-11-26).
- With the defaults the tracker is that of 2026-11-24: no behaviour change.
- The ISMRM 2015 scores of `docs/MMF_TRACTOGRAPHY.md` were measured before the
  changes of 2026-11-16 to 2026-11-24 and have not been re-scored.

## 2026-11-24 - `algorithm: mmf` with `mmf.hold`: non-tissue counts as the zone

- No new key. In `src/nim_tractography/advanceFrame.m` a node or stage whose
  confidence is not finite (no data: outside the volume or the mask, below the FA
  floor) counts as the zone of the hold scheme, as one below `mmf.hold_min` does.
- **Behaviour change** for runs with `mmf.hold: hold` or `march` (MMF-4h, MMF-4s):
  a tract crosses non-tissue on its buffer (held or marched) instead of running
  straight, non-tissue nodes no longer enter the buffer with a zero connection, its
  steps there count towards `mmf.coast_max` and are reported as coasted, and it is
  re-anchored where it reaches trusted tissue. Runs without `mmf.hold` are
  unchanged. The same change is made in the moving-frames test suite's copy of
  `advanceFrame.m`, where it removed the deviations of up to 2.7 boxes of the
  tracts whose fibre crosses a box without data just before the crossing.

## 2026-11-23 - `mmf.exit_delay` is obsolete too: no coast beyond the zone

- `tractography.mmf.exit_delay` (flat `mmf_exit_delay`) is still a key, so that
  existing configs load, but it has no effect: whatever its value the coast ends at
  the first trusted node beyond the zone, where the tract is re-anchored, the
  behaviour of the default `0`. `nim_tractography_mmf` warns
  (`mmf:obsoleteExitDelay`) when it is not 0; `meta.mmf` no longer has `exit_delay`.
  A config that sets it changes meaning.
- `advanceFrame.m`: the option `'ExitDelay'` is accepted and ignored, with the warning
  `advanceFrame:obsoleteExitDelay`; `info.hold` no longer has `exitDelay`. The code
  of the delay is commented out, not deleted. The same change is made in the
  moving-frames test suite's copy of `advanceFrame.m`.

## 2026-11-23 - `mmf.exit_tol` is obsolete: no exit test, whatever its value

- `tractography.mmf.exit_tol` (flat `mmf_exit_tol`) is still a key, so that existing
  configs load, but it has no effect: whatever its value, a tract leaving the zone is
  always re-anchored on the data, the behaviour of the default `Inf` since
  2026-11-17, and the stop reason `exit` no longer occurs. `nim_tractography_mmf`
  warns (`mmf:obsoleteExitTol`) when it is finite. `meta.mmf` no longer has
  `exit_tol`.
- **A config that sets a finite `exit_tol` changes meaning**: until now it stopped
  tracts leaving the zone more than `exit_tol` off the data; now they are re-anchored
  and go on. With `termination.angle_max: 0`, as in `config/mmf_dti_march.yml`,
  nothing tests the direction on leaving the zone; set `angle_max` for a test. The
  ISMRM 2015 scores of [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md), measured with
  `exit_tol: 0.5`, can no longer be reproduced by a setting.
- `advanceFrame.m`: the option `'ExitTol'` is accepted and ignored, with the warning
  `advanceFrame:obsoleteExitTol`; `info.hold` no longer has `exitTol`. The code of the
  test is commented out, not deleted. (`'ExitDelay'` was kept by this change; see the
  entry above.) The same change is made
  in the moving-frames test suite's copy of `advanceFrame.m`.

## 2026-11-17 - MMF-4s is the moving-frames scheme presented

- `config/mmf_dti.yml` (MMF-4a) and `config/mmf_dti_hold.yml` (MMF-4h) are no longer
  shipped configs: they are test fixtures now, `tests/fixtures/mmf_dti_4a.yml` and
  `tests/fixtures/mmf_dti_4h.yml`. `./bin/run_tractography.sh mmf_dti` and
  `mmf_dti_hold` therefore no longer find a config; `config/mmf_dti_march.yml`
  (MMF-4s) is the moving-frames preset.
- No key changed: `mmf.hold` still accepts `none` and `hold`, and a config that sets
  them runs as before. The docs present MMF-4s only: the descriptions, the score rows
  and the comparisons of MMF-4a and MMF-4h are removed from
  [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md) and the config tables. The entries below
  that name the two schemes or their configs describe the code as it was; the last
  commit with them in the docs is `db45c54`.

## 2026-11-17 - advanceFrame: 'BundleRule' and 'BundleLaw' removed

- No key changed: the tracker never passed them. `src/nim_tractography/advanceFrame.m`
  no longer has the options `'BundleRule'` and `'BundleLaw'` (2026-11-03 and
  2026-11-04), the stop reason `cross`, or `info.hold.bundleRule` / `bundleLaw`; a call
  with either option is rejected as an unknown option. Everything else in the file is
  as before, the `'ExitTol'` default of `Inf` and the non-finite connection included.
- `advanceFrame.m` is therefore no longer the moving-frames test suite's version byte
  for byte: the suite keeps the two options. The last commit with them is `dd5dee3`.

## 2026-11-17 - MMF-ml (multilayer moving frames) removed

- Removed: the MMF-ml scheme of 2026-11-07 and everything that existed only for it.
  `field: lift` is no longer a value of `tractography.field` (it is `dti | csd`
  again), for `algorithm: mmf` and for `algorithm: hinec`, where the lifts were a
  peak field. The whole group `tractography.lift.*` is gone, and so are
  `tractography.mmf.veto_arc` and `tractography.mmf.veto_tol` (the history veto,
  which only the MMF-ml copy of the scheme had). A config that sets any of them is
  rejected as an unknown key or value.
- Files removed: `src/nim_tractography/advanceFrame_ml.m`,
  `nim_tractography_mmf_ml.m`, `nim_lift_connection.m`,
  `src/nim_calculation/nim_lift_field.m`, `config/mmf_ml.yml`, `docs/MMF_ML.md`,
  `scripts/lift_field_check.py`, `tests/fixtures/make_lift_crossing_nim.m` and the
  tests `TestAdvanceFrameMl`, `TestLiftField`, `TestMmfHistoryVeto`.
  `runTractography` sends every `algorithm: mmf` run to `nim_tractography_mmf`.
- Kept: `seeding.cl_min` and `seeding.coherence_min`, which came with the same commit
  but are not part of the scheme. Cached lifts beside a dataset
  (`<nim>_lift_<hash>.mat`) are not deleted and are no longer read.
- The entries below that mention MMF-ml, `field: lift`, the veto or the `_ml` files
  describe the code as it was. The last commit with MMF-ml is `9c81caf`.

## 2026-11-17 - `mmf.exit_tol` and `mmf.coast_max` are `Inf` by default

- The defaults of `tractography.mmf.exit_tol` and `tractography.mmf.coast_max` are now
  `Inf` (they were `0.5` rad and `12` voxels of arc): no exit test and no cap of the
  coast. A tract leaving the degenerate zone is always re-anchored on the data, and a
  tract still in the zone coasts on until it leaves the volume or reaches `max_arc`. The tracker's own defaults (`nim_tractography_mmf`) follow. The ranges of the two keys are `[0, Inf]`.
- **Behaviour change** for every config with `mmf.hold: hold` or `march` (the default)
  that sets neither key: the stops `exit` and `coast` no longer occur. With
  `termination.angle_max: 0`, as in `config/mmf_dti_hold.yml` and
  `config/mmf_dti_march.yml`, nothing then tests the direction of a tract leaving the
  zone. Set `exit_tol: 0.5` and `coast_max: 12` for the former behaviour.
- The scores of [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md)
  were measured with the former defaults and were not measured again.
- A numeric key whose range has `Inf` as a bound takes `inf`, `Inf` or `.inf` in a
  config file and with `--set`; any other numeric key still rejects it.
- `advanceFrame.m` itself now defaults `'ExitTol'` to `Inf`
  (it was `'ReanchorTol'`), as the moving-frames test suite's version does. No run
  through the tracker changes: it always passes `mmf.exit_tol`. Only a direct call
  of `advanceFrame` with `'Confidence'` and no `'ExitTol'` loses its exit test.

## 2026-11-16 - `algorithm: mmf`: a non-finite connection no longer stops a tract

- No new key. `src/nim_tractography/advanceFrame.m` takes the moving-frames test
  suite's version, which differs from the one before in one line: `maxRot(bad) = NaN;`
  in `lieStep` is switched off. A non-finite connection at a stage of a step (outside
  the volume or the mask, below the FA floor, no principal axis) is taken as zero and
  the step is taken.
- **Behaviour change** for every run of `algorithm: mmf` (`nim_tractography_mmf`; not
  `nim_tractography_mmf_ml`, whose `advanceFrame_ml.m` keeps the line): a tract that
  leaves the tissue is no longer stopped there but runs on straight through non-tissue
  until it re-enters tissue, leaves the volume (`outside`) or reaches `max_arc`, and
  the track keeps those nodes. `fa`, `outside_mask` and `outside_domain` no longer
  occur in `meta.termination`. With `mmf.hold`, a coast that leaves the zone into
  non-tissue is not exit-tested and its `coast_max` count restarts, and the zero
  connection of such a run enters the hold ring. `fa`, `mask` and
  `termination.fa_min` no longer stop this tracker (their descriptions say so).
  Reverting the commit (the line, the tests and the notes) restores the tracker; the
  numbers of MMF_TRACTOGRAPHY.md that were measured with the stop are marked so.

## 2026-11-16 - `preprocessing.refit_zeroed_tensors`: the voxels the fit left at zero get a tensor

- New key `preprocessing.refit_zeroed_tensors` (logical, default `true`). The voxels
  of the mask that `nim_dt_spd` left at zero (no tensor, FA 0: no tissue to every
  tracker) get their log-linear least-squares tensor with the eigenvalues raised to
  1e-7 mm²/s (`src/nim_calculation/nim_dt_refit_zeroed.m`). Nearly all of them are the
  voxels whose least-squares tensor has a negative eigenvalue: `nim_dt_spd` sends them
  to BFGS (`lib/bfgs/vox_dt_bfgs.m`), whose tensor comes back 1e6 or more too large
  (it multiplies by 1000 where it should divide, and its gradient reads the wrong
  gradient directions) and is rejected by the bound on the eigenvalues. A voxel whose
  signals do not determine a tensor stays at zero. `vox_dt_bfgs.m` is not changed.
- Applied by `main` after `nim_fa` and again before the save (the voxels the improved
  mask adds), by `runTractography` to the nim it loads, so that a dataset made before
  reaches the trackers without holes (in memory: the file is not rewritten), and by
  `cc_extraction/extract_cc_tracks.m` after its `nim_fa`.
- **Behaviour change** for every pipeline and tractography run: the voxels that were
  holes now carry a tensor where their signals allow it. On the TrackerYoga phantom all
  352 holes (12% of the mask, b = 1000; 1697 of 1698 in the noisy set), with the
  tensors of the suite's refit to the last bit. On the ISMRM 2015 phantom 2681 of its
  8562 holes; the other 5881 stay at zero (5878 have no eigenvalue above 1e-7, 3 have
  b0 <= 0). 2196 of the 2681 lie at the edge of the mask, and they come out close to
  linear (FA median 0.98, 90th percentile 0.999, against a median of 0.07 for the
  voxels of the mask with a tensor): in least squares their third eigenvalue is
  negative in all of them and their second in 1354, and both are floored. These
  voxels now pass every FA threshold: seeding (`seeding.fa_min`), the FA stop, the
  mask improvement and the segmentation of `main`, and with `mmf.hold` their CL near 1
  makes them trusted (and seeded under `mmf.seed_trusted`); `seeding.cl_min` does not
  drop them either. The segmentation runs before the second call, so the voxels the
  improved mask adds are segmented with FA 0.
- `refit_zeroed_tensors: false` leaves them all at zero, as before. `main` reads it
  from the pipeline config and `runTractography` from the tracking config (a call
  without a config always refits): set it in both.

## 2026-11-16 - `mmf.seed_trusted`: seeds only in trusted data

- New key `tractography.mmf.seed_trusted` (logical, default `true`; flat option name
  `mmf_seed_trusted`), read by `algorithm: mmf` with `mmf.hold` `hold` or `march`: a
  seed whose confidence, read as the scheme reads it at a node (CL interpolated over
  the tissue and eroded by `mmf.hold_guard`), is below `mmf.hold_min` is not tracked.
  Such a seed has no trusted node and would coast straight along the filled axis.
  It is counted in `meta.mmf.seeds_skipped` under the new reason `zone`, its
  `debug.trace` record keeps its confidence, and `meta.mmf` gains `seed_trusted`.
  See [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md).
- **Behaviour change** for every run of `nim_tractography_mmf` with the scheme on, the
  schema default (MMF-4s) and `config/mmf_dti_hold.yml`, `config/mmf_dti_march.yml`
  included: the seeds in the zone, and within about `hold_guard` of it, are no longer
  tracked. `seed_trusted: false` restores the tracker as it was. `hold: none`
  (`config/mmf_dti.yml`) is unaffected, and so are the runs of
  `nim_tractography_mmf_ml` (`field: lift`, as `config/mmf_ml.yml`, or
  `mmf.veto_arc > 0`), which do not read the key.

## 2026-11-10 - `algorithm: mmf` is MMF-4s by default

- The defaults of `tractography.mmf.hold` and `tractography.mmf.reanchor_tol` are now
  `march` and `0.2` rad (they were `none` and `1e-3`): a config that only selects
  `algorithm: mmf`, or `--set algorithm=mmf` on the config of another tracker, runs
  MMF-4s. The trackers' own defaults (`nim_tractography_mmf`,
  `nim_tractography_mmf_ml`, which `runTractography(data, 'mmf')` reads) follow. The
  march reads `nim.eval`.
- **Behaviour change** for a config that selects `algorithm: mmf` and sets neither
  key. `config/mmf_dti.yml` now sets `hold: none` beside its `reanchor_tol: 0.001`
  and is the tracker it was (MMF-4a); `config/mmf_dti_hold.yml`,
  `config/mmf_dti_march.yml` and `config/mmf_ml.yml` set both keys and are unchanged.
  `termination.angle_max` is not part of this: the presets of MMF-4h and MMF-4s
  switch it off, a config that only selects the algorithm keeps its own.

## 2026-11-04 - advanceFrame: 'BundleRule' and 'BundleLaw'

- `src/nim_tractography/advanceFrame.m` takes the suite's version with the
  options `'BundleRule'` (labels of the seeds' bundles; two tracts of one
  bundle stop with reason `cross` on a step on which they would cross while
  one of them coasts; the option added as `'Bundle'` the day before) and
  `'BundleLaw'` (the divergence term of the march from the neighbouring
  tracts of the bundle; planar connection only). The tracker passes neither:
  no config key, no change in behaviour. See
  [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md).

## 2026-11-03 - the word "budget" is gone

- Every mention of the angle criterion as a "budget" in the help texts, docs,
  configs and tests now names the parameter: `termination.angle_max` (the limit
  per step being `min(angle_max * step, 90)` degrees). No key changed. Test
  methods were renamed accordingly (for example `angleMaxStopsASharpTurn`), the
  error identifier `stitching:budget` is `stitching:maxFragments`, and the
  non-angle uses say "limit" (`stitching.max_fragments`, `stitching.neighbors`).

## 2026-11-02 - `mmf.hold`: MMF-4h and MMF-4s

- New keys of `tractography.mmf`, for the tracker `algorithm: mmf`: `hold`
  (`none | hold | march`, default `none`: nothing changes for existing configs),
  `hold_min` (0.2), `hold_k` (3), `hold_guard` (0.5 voxel), `coast_max` (12 voxels
  of arc), `exit_tol` (0.5 rad) and `exit_delay` (0 voxels of arc); flat option names
  `mmf_hold`, `mmf_hold_min`, `mmf_hold_k`, `mmf_hold_guard`, `mmf_coast_max`,
  `mmf_exit_tol`, `mmf_exit_delay`. With `hold` or `march` a tract coasts through
  degenerate data (a crossing fitted as a pancake, CL below `hold_min`), on the held
  connection of its last trusted nodes (MMF-4h) or on that curvature and fan-out
  marched by the flatness of the connection (MMF-4s). See
  [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md), with scores on the ISMRM 2015 phantom.
- New termination reasons of the tracker: `coast`, `exit`, `focus`. `meta.mmf`
  gains the settings above, `zone_fraction` and `coasted_fraction`; the `debug.trace`
  records gain `coasted` and `confidence`.
- New warning `mmf:holdZone`: more than 40% of the tissue voxels below `hold_min`.
- New tracker configs `config/mmf_dti_hold.yml` and `config/mmf_dti_march.yml`
  (`mmf_dti` with `hold` set, `reanchor_tol: 0.2` and `termination.angle_max: 0`:
  with the scheme the stops of `angle_max` are the exit test's, and the scores do not
  change without it, see [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md#angle-max)).
- `src/nim_tractography/advanceFrame.m` takes the suite's version with the whole hold
  scheme ('Confidence', the 'Hold*' options, 'CoastMax', 'ExitTol', 'ExitDelay', and the
  `info` fields `coasted`, `confidence`, `held`, `spread`), and 'HoldCurvature' 'march'
  works with three frame vectors there (the matrix law of the flat connection).

## 2026-10-20 - `algorithm: mmf` selects the moving-frames tracker

- `algorithm: mmf` is a permitted value again and now selects the new moving
  frames tracker `nim_tractography_mmf` (scheme `advanceFrame.m`: the carried
  orthonormal frame is transported by the connection 1-forms of the data's frame
  field with a closed-form exponential step, exact for a planar arc of
  constant curvature at any step size, to the order of the integrator on a
  fibre with torsion; see [MMF_TRACTOGRAPHY.md](MMF_TRACTOGRAPHY.md)).
  It is unrelated to the tracker removed below; only the name is reused.
  `algorithm` takes `hinec | standard | mmf | stitching | template`.
- New group `tractography.mmf`: `mode` (`transport | reanchor | adaptive`,
  default `adaptive`), `reanchor_tol` (default `1e-3` rad) and `gradient_delta`
  (default `1e-3` voxels); flat option names `mmf_mode`, `mmf_reanchor_tol`,
  `mmf_gradient_delta`.
- For `algorithm: mmf`, `integrator.method: euler | rk2 | rk4` selects the Lie
  group integrator of order 1, 2, 4 (Lie-Euler, exponential midpoint, CF4);
  `rkf45` is rejected. `field` must be `dti` (`csd` is rejected). ACT masks are
  not used by this tracker.
- The "used by" column of the reference changes accordingly: `debug.trace` and
  `debug.trace_max` now list `mmf`; the `csd.*` keys and the rkf45 keys
  (`integrator.tolerance`, `step_min`, `step_max`) no longer do.
- For `algorithm: mmf`, `termination.angle_max` (through `nim_angle_limit`,
  `min(angle_max * step, 90)` degrees per step) bounds both the rotation of a
  frame step and the turn of the heading as the data see it (the data's `e1`
  at the end of a step against the heading at its start, in every mode), so a
  re-anchoring cannot exceed `angle_max`; the 90 degree ceiling is a real cap
  for this tracker (warning `nim_config:angleMaxCapped` instead of
  `angleMaxInert`), and `angle_max: 0` keeps a safety ceiling of 180 degrees
  per step at singular data (reported as `no_direction`).
- With `algorithm: mmf`, the `debug.trace` records have the hinec layout
  (`pos`, `dir`, `fa`, `h`, `chord`, `turn`, `flip`, `n_steps`, `termination`)
  plus `drift`, `reanchored`, `kappa`, `s`; `nim_track_diagnose` reads both.
- New tracker config `config/mmf_dti.yml` (CF4, spline kernel, adaptive mode).
  Output file `tracks_mmf_<timestamp>.mat`.

## 2026-10-20 - mmf tracker removed

- The `mmf` tracking algorithm (`algorithm: mmf`, the connection-form Method of
  Moving Frames tracer) has been removed, together with the per-run moving-frame
  geometry step it required. `algorithm: mmf` is no longer a permitted value;
  `algorithm` takes `standard | hinec | stitching | template`. A config that still
  says `algorithm: mmf` must be changed to the tracker it meant (before July 2026
  that label denoted today's `hinec`).
- `field: dwi` (frame and curvature fitted directly to the DW signal) has been
  removed. `field` takes `dti | csd`.
- The `tractography.mmf` group (`mmf.anchor`, option `mmf_anchor`) is gone.
- The stitching tracker keeps its direction mode only: `stitching.geometry` and
  `stitching.max_curvature` have been removed. `stitching.curvature_tolerance`
  and `stitching.torsion_tolerance` remain in the schema; the endpoint graph
  applies them only when a per-endpoint curvature/torsion table is handed to
  `nim_stitch_fragments`, which the pipeline no longer supplies.
- The configs `mmf_dti.yml`, `mmf_csd.yml`, `ismrm_wholebrain_mmf.yml`,
  `ismrm_wholebrain_mmf_csd.yml`, `stitching_mmf_dti.yml` and
  `stitching_mmf_csd.yml` have been deleted.
- The "MMF geometry" tier of the tract-assessment pipeline
  (`scripts/tract_assessment/geometry.py`) is unaffected: it is a per-streamline
  curvature statistic of any tractogram, not the tracker.

## Schema rework - canonical nested configuration (current)

The configuration surface is now declared once, in
`src/nim_utils/nim_config_schema.m`. Defaults, validation, unknown-key
rejection, legacy migration, the flat option names the trackers read, and the
[configuration reference](YAML_CONFIG.md) are all derived from it. Old configs
still load; each superseded key produces a deprecation warning naming its
replacement.

### Structure

- Config gained **two levels of nesting** (`section.group.key`) and inline lists.
  A third level is a parse error. The previous parser was indentation-blind and
  silently misparsed nested YAML rather than rejecting it.
- Unknown keys are now an **error**, not a silent no-op - which is how
  `rkf_tolerance` (hinec) and `rkf_tol` (mmf) came to mean the same thing under two
  names.
- Every parameter, `preprocessing.*` included, is reachable from the CLI via
  `--set <path>=<value>` on both launchers.
- [YAML_CONFIG.md](YAML_CONFIG.md) is now **generated** from
  `src/nim_utils/nim_config_schema.m` by `src/nim_utils/nim_config_docs.m`, with
  a test that fails if code and docs drift. Do not edit it by hand.

### Renamed and redefined keys

- `integration_order` -> `integrator.method`. The old key **spelled a method
  selector as a number**: `5` selected RKF45. That value was not wrong
  numerically - the implementation uses Dormand-Prince coefficients and advances
  on the 5th-order solution, keeping the embedded 4th-order one for error control
  - but a method name belongs in a method key. The values are now named: `euler | rk2 | rk4 | rkf45`.
- `max_steps` -> `termination.max_arc`. The old key counted integration steps, so
  halving the step size silently halved how far a track could travel. `max_arc` is an
  arc length in voxels; `max_steps` is derived as `ceil(max_arc / step)`.
- `min_length` -> `termination.min_arc`, an arc length in **voxels**, and it is
  now actually enforced. It had been defaulted and then never read by the hinec
  and standard trackers - a schema-validated key that every config set was
  honoured by exactly one of the three.
- `termination.angle_max` is documented, and implemented, as degrees of turning
  per **voxel of arc**, not per step: the limit for one step is
  `angle_max x step`, so refining the step does not loosen the constraint.
  Because tangents are sign-aligned (`v1` is a line field), a measured turn
  never exceeds 90 degrees, so any `angle_max` above `90/step` is *inert* rather than
  merely loose; the loader warns when a config lands there. `angle_max: 0`
  disables the criterion outright. See `src/nim_utils/nim_angle_limit.m`.
- `interpolation.method` gained `spline` alongside `trilinear` and `cubic`. The
  three differ in smoothness - C0, C1 (Keys cubic convolution, *not* a spline)
  and C2 - which caps the order a Runge-Kutta method can reach. See
  [Solution Verification](CONVERGENCE.md) for the measured orders.
- `interpolation.upsample` is implemented: the direction field is sampled on a
  grid of spacing `1/upsample` voxels before the interpolants are built. Above 1
  refines, below 1 coarsens. The coordinate frame is unchanged, so step sizes and
  lengths stay comparable across factors.
- `tractography.act` now defaults to **false**. It is read only by the hinec
  tracker.
- New filter predicates `filter.endpoints_in` (one end in each of two regions)
  and `filter.contained_in` (every point inside a corridor). Together with
  `filter.include_roi` and `filter.exclude_roi` these express the ISMRM 2015
  bundle definition.

### Retired keys

Retired keys are accepted with a warning and dropped, never silently migrated -
mapping a key that had no effect onto one that does would change behaviour.
`src/nim_utils/nim_config_retired.m` holds the list and the reason for each.

- Eight keys no tracker ever read: `gate_power`, `crossing_cp`, `curv_beta`,
  `crossing_detect`, `swing_ratio_max`, `transport_gate`, `transport_strength`,
  `bishop_eps`.
- `fa_threshold`, which was printed but never used to terminate. Use
  `termination.fa_min` to stop tracking, or `seeding.fa_min` to restrict seeding.
- `order`, a legacy compatibility key read by no tracker as an option.
- `sel_power`, **removed from the hinec tracker entirely**. It re-weighted each
  stencil voxel by `alignment^sel_power`, biasing interpolation toward the
  incoming direction. For DTI there is one principal eigenvector per voxel, so
  there was nothing to disambiguate; it simply bent a single-valued field toward
  the current heading, which is self-reinforcing, and it made the ODE
  direction-dependent (`dx/ds = v(x, dx/ds)`), so classical Runge-Kutta order
  theory no longer applied. HINEC tracking is now interpolation and integration
  only. CSD still selects the FOD peak nearest the incoming tangent, because
  reducing a multi-valued field to one direction is structurally required, but
  the alignment exponent on top of it is gone. The old MMF tracker's separate
  `mmf.frame_sel_power`, the same mechanism applied when building its moving
  frame, has since been retired as well.

---

## History

Everything below predates the schema rework and is kept as a record of how the
configuration system was introduced. It describes the **flat key names and
validation rules that the rework replaced**; for current behaviour read the
section above, or the generated [configuration reference](YAML_CONFIG.md).

### Overview

Implemented a comprehensive YAML-based parameter configuration system for the HINEC pipeline, making parameter management easy and reproducible.

### What Changed

#### New Files Created

**Configuration System**:

- `nim_utils/load_config_yaml.m` - YAML parser with validation
- `config/hinec_default.yml` - Default balanced configuration
- `config/hinec_dti_cubic.yml` - Publication-quality preset
- `config/hinec_dti_fast.yml` - Quick testing preset
- `config/irontract.yml` - IronTract challenge preset

**Documentation**:

- `docs/YAML_CONFIG.md` - Complete configuration reference (124 KB)
- `config/README.md` - Quick reference for config directory
- `test_yaml_config.m` - Validation test script

#### Modified Files

**Core Pipeline**:

- `run_hinec.sh` - Added optional config file argument
- `main.m` - Added YAML config support (backward compatible)
- `runTractography.m` - Added YAML config support (backward compatible)
- `README.md` - Added YAML quick start section

> Paths in the two lists above predate the source reorganisation: the MATLAB
> sources moved under `src/`, the launchers under `bin/`, and the test script to
> `tests/test_yaml_config.m`. `docs/YAML_CONFIG.md` is now generated rather than
> written by hand.

### Key Features

#### 1. Easy Parameter Management

**Before** (editing source code):
```matlab
% Edit runTractography.m:88-93
options.seed_density = 4;
options.step_size = 0.5;
options.termination_fa = 0.15;
options.angle_thresh = 35;
options.max_steps = 1000;
options.min_length = 35;
```

**After** (editing YAML file):
```yaml
# config/my_experiment.yml
tractography:
  seed_density: 4
  step_size: 0.5
  termination_fa: 0.15
  angle_thresh: 35
  max_steps: 1000
  min_length: 35
```

> **Superseded.** These flat key names no longer load without a deprecation
> warning. The canonical form is `tractography.seeding.density`,
> `tractography.integrator.step`, `tractography.termination.fa_min`,
> `termination.angle_max`, `termination.max_arc` and `termination.min_arc`.

#### 2. Preset Configurations

Four ready-to-use presets for common scenarios:

| Preset | Integration | Speed | Use Case |
|--------|-------------|-------|----------|
| `hinec_default.yml` | RK4 | Baseline | Standard analysis |
| `hinec_dti_cubic.yml` | RKF45 adaptive | 2-3x slower | Publications |
| `hinec_dti_fast.yml` | RK2 | 3-5x faster | Parameter testing |
| `irontract.yml` | RK4 | Baseline | IronTract challenge |

> **Superseded.** The config set has since been reorganised around one naming
> rule per family - tracker configs `<algorithm>_<field>[_<variant>].yml`,
> dataset configs `<dataset>[_variant].yml`. See `config/README.md` for the
> current list and what each preset is for.

#### 3. Automatic Validation

Parameters are validated when loaded:
```matlab
✓ Parameter validation passed
```

**Checks include**:

- Step size must be positive
- Angle threshold in (0, 180]
- Integration order in {1, 2, 4, 5}
- RKF bounds: step_min < step_max
- RKF safety factor in (0, 1]
- RKF tolerance > 0

> **Superseded.** Ranges and permitted values now come from the `range` and
> `allowed` fields of `src/nim_utils/nim_config_schema.m`, so this list cannot
> drift from the code. Two entries are no longer true as written: integration
> order is gone (`integrator.method` takes `euler | rk2 | rk4 | rkf45`), and
> `termination.angle_max` is a rate in degrees per voxel of arc with a range of
> `[0, 3600]`, where `0` means "criterion disabled".

#### 4. Backward Compatibility

All existing code continues to work:

```matlab
% Legacy usage - still works
runTractography('data.mat', 'hinec');

% New YAML usage
config = load_config_yaml('config/hinec_dti_cubic.yml');
runTractography('data.mat', config);
```

### Usage Examples

> **Superseded.** The launchers now live under `bin/`, so every `./run_hinec.sh`
> below is `./bin/run_hinec.sh` today, and the programmatic example sets flat
> field names that have since been nested. Tractography-only iteration on an
> already-preprocessed dataset goes through `bin/run_tractography.sh`, which did
> not exist yet.

#### Basic Usage

```bash
# Use default config
./run_hinec.sh data/subject processed.mat

# Use custom config
./run_hinec.sh data/subject processed.mat config/hinec_dti_cubic.yml
```

#### Create Custom Config

```bash
# Copy template
cp config/hinec_default.yml config/my_experiment.yml

# Edit parameters
nano config/my_experiment.yml

# Run with custom config
./run_hinec.sh data/subject processed.mat config/my_experiment.yml
```

#### Programmatic Usage

```matlab
% Load and modify config
config = load_config_yaml('config/hinec_default.yml');
config.tractography.seed_density = 8;
config.tractography.termination_fa = 0.05;

% Run with modified config
runTractography('data.mat', config);
```

### Parameter Organization

#### Preprocessing Section

- Denoising settings
- Motion/eddy correction
- Brain mask improvement
- Atlas selection
- T1 registration (optional)

#### Tractography Section
- Algorithm selection (standard/hinec)
- Integration method (Euler/RK2/RK4/RKF45)
- Step size control
- RKF45 adaptive parameters
- Seeding strategy
- Termination criteria
- ACT configuration

#### Output Section
- Output directory
- Filename timestamps
- Auto-visualization

> **Superseded.** There is no top-level `output:` section: output directories
> and timestamps are handled by the run-directory system, and `runTractography`
> no longer draws figures. The only output key is
> `tractography.output.arc_step`. The tractography section has also gained a
> third algorithm (`mmf`), an `interpolation` group, ROI seeding and the track
> `filter` group.

### Testing

Run validation test:

```matlab
test_yaml_config
```

> The script now lives at `tests/test_yaml_config.m`, and the schema itself is
> covered by `tests/unit/TestConfigSchema.m` and `tests/unit/TestConfigYaml.m`.
> The transcript below is the original output and no longer matches.

Expected output:
```
=== HINEC YAML Configuration System Test ===

Test 1: Loading default configuration...
  ✓ Default config loaded successfully

Test 2: Loading high precision configuration...
  ✓ High precision config loaded

Test 3: Parameter validation...
  ✓ All parameter ranges validated

Test 4: Checking preset configurations...
  ✓ All preset configs found

Test 5: RKF45 parameter validation...
  ✓ RKF45 parameters validated

Test 6: Comparing configurations...
  [comparison table]

========================================
ALL TESTS PASSED ✓
========================================
```

### Benefits

#### For Users
1. **Easy parameter changes** - Edit YAML files instead of source code
2. **Reproducibility** - Version control configurations in git
3. **Presets** - Quick access to validated parameter sets
4. **Safety** - Automatic validation prevents invalid parameters

#### For Developers
1. **Centralized configuration** - All parameters in one place
2. **Type safety** - Validation catches errors early
3. **Backward compatibility** - Legacy code still works
4. **Extensibility** - Easy to add new parameters

### Documentation

- **Complete reference**: [YAML_CONFIG.md](YAML_CONFIG.md)
- **Quick reference**: `config/README.md` in the repository
- **RKF45 guide**: [RKF_Usage.md](RKF_Usage.md)
- **Main README**: `README.md` in the repository

### Migration Guide

#### For Existing Users

No changes required. Existing usage patterns continue to work:

```matlab
% This still works exactly as before
runTractography('data.mat', 'hinec');
```

To use YAML configs:

```matlab
% New usage (recommended)
config = load_config_yaml('config/hinec_default.yml');
runTractography('data.mat', config);
```

#### For Script Users

Update shell scripts to use config files:

**Before**:
```bash
./run_hinec.sh data/subject processed.mat
```

**After** (optional, but recommended):
```bash
./run_hinec.sh data/subject processed.mat config/my_experiment.yml
```

### Future Enhancements

Potential improvements:

1. JSON support (in addition to YAML)
2. GUI config editor
3. Config validation CLI tool
4. Parameter optimization suggestions
5. Automatic config generation from logs

### Technical Details

#### YAML Parser

Simple MATLAB-compatible YAML parser that handles:

- Key-value pairs
- Nested sections
- Comments
- Booleans (`true`/`false`)
- Numbers (integers and floats)
- Strings (quoted and unquoted)

**Limitations**:

- No support for arrays/lists
- No support for complex YAML features (anchors, aliases, etc.)
- For HINEC config needs only

For complex YAML needs, consider visiting: [yamlmatlab](https://github.com/ewiger/yamlmatlab)

> **Superseded.** Parsing now lives in `src/nim_utils/nim_yaml_parse.m`. It
> supports inline lists (`roi: [41, 42]`), which ROI seeding and the track
> filters need, and it is indentation-aware: two levels below a section are
> accepted and a third is a parse error rather than a silent misparse. Anchors
> and aliases are still unsupported.

#### Validation Strategy

Two-phase validation:

1. **Syntax validation** - During YAML parsing
2. **Semantic validation** - After loading complete config

**Validation errors halt execution early** - prevents invalid tractography runs.

### Credits

Implementation Date: 2025-01-18

Based on code review findings and parameter management requirements.

### See Also

- [RKF Implementation](RKF.md) - RKF45 technical details
- [Tractography Guide](TRACTOGRAPHY.md) - the FACT tracker
- [YAML Configuration Reference](YAML_CONFIG.md) - the current, generated
  parameter reference
