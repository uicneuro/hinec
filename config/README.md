# HINEC Configuration Files

YAML configs for the HINEC pipeline. Every file has two top-level sections —
`preprocessing:` and `tractography:` — parsed by `src/nim_utils/load_config_yaml.m`.

**The parameter reference is [docs/YAML_CONFIG.md](../docs/YAML_CONFIG.md)**, which is
*generated* from `src/nim_utils/nim_config_schema.m` and is the only place parameters
are documented. This file covers naming conventions only; do not duplicate parameter
tables here, or they will drift.

Configs use **two levels of nesting** below a section (`section` → `group` → `key`);
a third level is a parse error. Inline lists (`roi: [41, 42]`) are supported. Every
key is optional, so a working config can be three lines:

```yaml
tractography:
  algorithm: hinec
  seeding:
    roi: [SLF_L, SLF_R]
```

Any parameter can be overridden on the command line, including `preprocessing.*`:

```bash
./bin/run_tractography.sh hinec_dti --set integrator.step=0.05
./bin/run_hinec.sh data/x x.mat config/y.yml --set preprocessing.run_eddy=false
```

## The naming convention (one rule per family)

There are exactly **two kinds** of config, and each follows one naming rule:

| Family | Drives | Name rule | The `preprocessing:` block | The `tractography:` block |
|---|---|---|---|---|
| **Dataset** | `run_hinec.sh` (build the nim, once) | `<dataset>[_variant].yml` | **meaningful** (denoise, eddy, registration…) | a sane default |
| **Tracker** | `run_tractography.sh` (iterate on a built nim) | `<algorithm>_<field>.yml` | minimal (just `denoise_method`) | **meaningful** |

Plus one special file, **`hinec_default.yml`** — the fallback used when no config is
given. It is the only config that pairs a full preprocessing block with a general-purpose
hinec DTI tractography block (cubic interpolation + RK4 + ACT).

## The three orthogonal axes

A tracker config's identity is three independent knobs. Its **filename encodes the
first two**; the third is a knob with a per-algorithm default.

1. **`algorithm:`** — *which tracker*. `standard` (FACT) | `hinec` (interpolated
   streamlines) | `mmf` (moving frames: the carried frame is transported by the
   connection of the data, exponential step — [docs/MMF_TRACTOGRAPHY.md](../docs/MMF_TRACTOGRAPHY.md))
   | `stitching` (experimental tractlet stitching). This is the dispatch key.
2. **`field:`** — *where the local direction comes from*. `dti` (tensor principal
   eigenvector) | `csd` (CSD FOD peaks; needs the `csd_*` params, cached as
   `<source>_csd.mat`). `hinec` and `stitching` accept either; `standard` and `mmf`
   are DTI-only.
3. **`integrator.method:`** — *the numerical stepping scheme (how, and how far,
   to advance)*. This is **not** the direction. `euler` | `rk2` | `rk4` |
   `rkf45`, spelled the same way for every tracker. The old
   `integration_order: 1|2|4|5` is a legacy alias and migrates automatically —
   it spelled a method selector as a number. The value `5` selected RKF45, and
   that was not wrong numerically - the implementation uses Dormand-Prince
   coefficients and advances on the 5th-order solution, keeping the embedded
   4th-order one for error control - but a method name belongs in a method key.
   For `mmf`, `euler` | `rk2` | `rk4` select the Lie group integrator of order
   1 | 2 | 4 (Lie-Euler, exponential midpoint, CF4) built around the exponential
   step; `rkf45` is not applicable (the step has no embedded error estimate) and
   is rejected.

> Direction (`field`, `interpolation.method`) and integrator are genuinely
> independent: you can hold one fixed and sweep the other. Settings that don't apply
> to the chosen combination (e.g. `csd.lmax` when `field: dti`) are simply ignored
> — that is expected, not a bug.

### Direction shaping: the interpolation kernel

For `hinec`, the direction at a sub-voxel point is interpolated from the voxel
grid. Because `v1` is a **line** field — the sign the eigensolver writes for each
voxel is arbitrary — the tracker interpolates the dyadic `v1*v1'`, which is
invariant under `v -> -v`, and recovers the principal eigenvector from it.
Interpolating the signed components directly would average across disagreeing
signs and collapse the result toward zero.

`interpolation.method` selects the spatial kernel, and the three differ in
**smoothness**, which is what caps the reachable order of the integrator:

| | class | what it is |
|---|:--:|---|
| `trilinear` | C⁰ | straight lines between samples; kinked at every voxel face |
| `cubic` | C¹ | Keys cubic *convolution*, a fixed 4×4×4 stencil — **not** a spline |
| `spline` | C² | a genuine cubic spline; one global solve, then local evaluation |

A Runge–Kutta method needs enough continuous derivatives in the right-hand side
to express its formal order. Measured on ISMRM 2015, RK4 reaches order **2.00**
on trilinear, **3.06** on cubic and **4.00** on spline — one order per
derivative. See [Convergence & Verification](../docs/CONVERGENCE.md).

`interpolation.upsample` is the **space axis**: the field is sampled on a grid of
spacing `1/upsample` voxels before the interpolants are built. Above 1 refines,
below 1 coarsens; the coordinate frame is unchanged, so runs at different factors
stay directly comparable.

> **`sel_power` has been removed.** It reweighted neighbours by alignment with
> the incoming tangent, which made the ODE's right-hand side depend on the
> trajectory that reached it — there is no justification for that with DTI, where
> each voxel holds one eigenvector and there is nothing to disambiguate. HINEC is
> now interpolation + integration only. For CSD, nearest-peak selection is kept
> because it is structural, but the alignment exponent is gone.

## The configs

### Tracker configs — `<algorithm>_<field>[_<variant>].yml`  (for `run_tractography.sh`)

|            | `field: dti`      | `field: csd`      |
|------------|-------------------|-------------------|
| **standard** (FACT) | `standard_dti.yml` | — *(FACT is DTI-only)* |
| **hinec** (interpolated) | `hinec_dti.yml` (+ variants below) | `hinec_csd.yml` |
| **mmf** (moving frames) | `mmf_dti_march.yml` (MMF-4s), `mmf_dti_mmf4c.yml` (MMF-4c) | — *(DTI only; `csd` is rejected)* |

- `standard_dti` — FACT, discrete voxel tensors, no interpolation. Deterministic baseline.
- `hinec_dti` / `hinec_csd` — interpolated streamlines, trajectory-dependent
  direction, RKF45 + trilinear by default, optional ACT. `hinec_csd` computes
  its own FOD peaks (`nim_csd`) at track time — no separate step needed.
- `mmf_dti_march` — moving frames tractography (`advanceFrame`), MMF-4s: the fibre
  carries an orthonormal frame transported by the connection of the data with the
  closed-form exponential step; CF4 (`rk4`), spline kernel, adaptive re-anchoring
  (`mmf.mode: adaptive`, `mmf.reanchor_tol` 0.2 rad). Through degenerate data (a
  crossing fitted as a pancake) it coasts instead of reading them, on the curvature
  and fan-out of its last trusted nodes marched by the flatness of the connection.
  No `angle_max` (`termination.angle_max: 0`). ACT masks are not used. See
  [docs/MMF_TRACTOGRAPHY.md](../docs/MMF_TRACTOGRAPHY.md). The confidence
  floor `mmf.hold_min` belongs to the dataset: the tracker warns when it marks more
  than 40% of the tissue.
  MMF-4s (`mmf.hold: march`, `mmf.reanchor_tol` 0.2 rad) is also the schema default:
  it is what `algorithm: mmf` runs in a config that sets neither key. Its buffer, its
  rule and its zone are schema defaults too: a buffer of 18 trusted nodes
  (`mmf.hold_k`) and after a coast a re-anchoring only where the tensor axis lies within
  0.6 rad of the heading (`mmf.agree_tol`), both since 2026-12-04, and since 2026-12-09
  the combined zone (`mmf.confidence: cl_csd`): a point is untrusted only where the
  tensor CL is below 0.2 (`mmf.hold_min`) and the CSD has two or more peaks that count
  (`mmf.peak_ratio` 0.5). Step 2 fits the CSD peaks from `tractography.csd.*` and caches
  them beside the nim. A dataset without CSD is tracked with the zone of CL alone, and
  the tracker says so (warning `mmf:noCsd`); `--set mmf.confidence=cl` asks for that
  zone, which was the default from 2026-12-04 to 2026-12-09. In the zone MMF-4s coasts
  on its buffer and never follows a peak.
- `mmf_dti_mmf4c` — MMF-4c (2026-12-04): `mmf_dti_march` whose zone and whose direction
  in the zone come from the CSD peaks. The zone is where a voxel has two or more CSD
  peaks that count (`mmf.confidence: csd_peaks`, `mmf.peak_ratio` 0.5); inside it the
  tract follows the CSD peak nearest its heading where one lies within
  `mmf.follow_tol` (0.6 rad) of it (`mmf.follow: csd_peaks`), and coasts on its buffer
  elsewhere. Step 2 fits the CSD peaks from `tractography.csd.*` and caches them beside
  the nim.

> These are **generic** tracker configs: one `algorithm`/`field` pair each,
> schema defaults everywhere else. They are *not* the setup the ISMRM-2015 scores
> were produced with — that is the `ismrm_wholebrain` family below. Use them to
> exercise a tracker; use `ismrm_wholebrain*` to produce a number.

**hinec DTI variants** — same tracker, distinct *reusable* knob-sets (the `_<variant>` suffix):

| Config | What makes it distinct |
|---|---|
| `hinec_dti_cubic` | `interp_method: cubic` + RKF45 — the cubic high-precision config |
| `hinec_dti_cubic_recall` | cubic + aggressive termination (`termination_fa 0.05`, `angle 60`) to push coverage/recall |
| `hinec_dti_euler` | Euler (`integrator.method: euler`) + trilinear — didactic / FACT-vs-high-order comparison |
| `hinec_dti_fast` | RK2 (`integrator.method: rk2`), coarse steps & seeding — quick parameter screening |

### The scored family — `ismrm_wholebrain*.yml`  (for `run_tractography.sh`)

The configs behind every ISMRM-2015 number in the repo. Both share ONE set of
thresholds, seeding and output (`seeding.fa_min 0.10` / `termination.fa_min 0.08`,
`density 1`, `angle_max 225`, `max_arc 400`, `min_arc 15`, `arc_step 0.5`, RK4 at
step 0.25) and differ on exactly one axis, `field`:

| Config | `algorithm` | `field` | kernel | Note |
|---|---|---|---|---|
| `ismrm_wholebrain.yml` | `hinec` | `dti` | `spline` (C²) | **The report's method** — RK4 on the interpolated field. Whole-brain F1 **0.350**. |
| `ismrm_wholebrain_csd.yml` | `hinec` | `csd` | `spline` (C²) | Same tracker on FOD peaks. F1 0.346. |

`seeding.roi: []` (whole brain) is the point of these configs — the scorer segments
26 bundles out of ONE tractogram, so only a whole-brain run has a meaningful
denominator. For a single bundle, override it rather than editing the file:

```bash
./bin/run_tractography.sh ismrm_wholebrain --score --set seeding.roi=UF_left
```

The number then lives in `scoring/renauld2023/bundle.txt`, not in `mean_f1` — see
[docs/TRACTOGRAPHY.md](../docs/TRACTOGRAPHY.md) § *Bundle (ROI) tractography*.

`config/reference.yml` is the companion sweep base for the convergence/interpolation
ladders of [docs/CONVERGENCE.md](../docs/CONVERGENCE.md); it is cited by name in the
report, so neither it nor `ismrm_wholebrain.yml` is renamed.

### The FiberCup scored configs — `fibercup_mmf4s.yml` and `fibercup_mmf4c.yml`  (for `run_tractography.sh`)

MMF-4s on the FiberCup phantom, the config behind the FiberCup numbers of
[docs/MMF_TRACTOGRAPHY.md](../docs/MMF_TRACTOGRAPHY.md): the combined zone
(`mmf.confidence: cl_csd`, since 2026-12-09: the tensor CL below `mmf.hold_min` 0.2 and
two or more CSD peaks, `mmf.peak_ratio` 0.5), a buffer of 18 nodes (`mmf.hold_k`), the
re-anchor rule at 0.6 rad (`mmf.agree_tol`), tracking in the plane (`planar: xy`), 49
seeds per voxel, `termination.fa_min` 0.03 and no removal of short tracts. It runs on
the nim that `fibercup.yml` builds and needs no `--set`:

```bash
./bin/run_tractography.sh fibercup_mmf4s --source data/fibercup/hinec_pipeline/fibercup.mat
python3 scripts/fibercup_score.py <run dir>
```

Its header gives the `--set` lines of the two baselines of the comparison (RK4 and
MMF-4a), which run from `fibercup.yml`. These are settings of this phantom; its buffer
(18 nodes), its rule (0.6 rad) and its zone are the schema defaults of MMF-4s.
Until 2026-12-04 the config had the zone of the CSD peaks alone (`mmf.confidence:
csd_peaks`, `mmf.peak_ratio` 0.5), the FiberCup setting of 2026-12-03 on which the
earlier FiberCup scores were measured; that setting is `fibercup_mmf4s --set
mmf.confidence=csd_peaks`. From 2026-12-05 to 2026-12-09 it had the zone of the tensor
CL alone (`--set mmf.confidence=cl`): on this phantom CL is below 0.2 in 76% of the
tissue, so MMF-4s with the CL zone tracks few seeds and leaves most of its tracts
without a connection. The combined zone is 51% of the tissue and scores like the
CSD-peak zone ("The combined zone of MMF-4s" in the docs).

`fibercup_mmf4c.yml` is the same config with the zone of the CSD peaks and
`mmf.follow: csd_peaks`, which makes it **MMF-4c** (2026-12-04): inside untrusted data a
tract follows the CSD peak nearest its heading, where one lies within `mmf.follow_tol`
(0.6 rad, the schema default) of it, instead of coasting on its buffer. It gives the
same options as `fibercup_mmf4s` with `--set mmf.confidence=csd_peaks --set
mmf.follow=csd_peaks`:

```bash
./bin/run_tractography.sh fibercup_mmf4c --source data/fibercup/hinec_pipeline/fibercup.mat
python3 scripts/fibercup_score.py <run dir>
```

A test of this phantom runs RK4, MMF-4a and MMF-4s side by side on every seed
(since 2026-12-14 MMF-4s tracks every seed; MMF-4c, out of the current paper, tracks only
the seeds in trusted data). The schema default of `mmf.follow` stays `none`. On
brain data MMF-4c is `mmf_dti_mmf4c.yml`.

MMF-4s (the only MMF-4s since 2026-12-15) tracks every seed (`mmf.seed_highest_peak` and `mmf.seed_fill_buffer`, both on by
default since 2026-12-14): a seed in the zone follows the largest CSD peak (within
`mmf.follow_tol` of its heading) until its buffer holds `mmf.hold_k` connections, then
propagates on the buffer's curvature until trusted data, where the usual MMF-4s takes over.
A seed in trusted data is tracked as before. `--set mmf.seed_highest_peak=false` gives the
MMF-4s of before 2026-12-14 (seeds in trusted data only); `--set mmf.seed_fill_buffer=false`
the version of 2026-12-09 (follow the peak all the way to trusted data). Ignored with
`mmf.follow: csd_peaks` (MMF-4c); without CSD peaks only the trusted seeds are tracked.

Since 2026-12-14 the coast of MMF-4s is also pulled toward the CSD peaks
(`mmf.coast_pull`, default 0.25): at a node that coasts on its buffer, where a CSD peak lies
within `mmf.follow_tol` (0.6 rad) of the heading, the heading turns a quarter of the way
toward the peak nearest it per voxel of arc; the buffer's curvature is kept. `0` gives the
plain coast. MMF-4c (`follow: csd_peaks`) is not affected.

### Dataset configs — `<dataset>[_variant].yml`  (for `run_hinec.sh`)

| Config | What it builds |
|---|---|
| `ismrm2015.yml` | ISMRM-2015 phantom, no T1 registration |
| `ismrm2015_t1reg.yml` | ISMRM-2015 phantom **with** T1→MNI registration |
| `irontract.yml` | IronTract Challenge dataset |
| `fibercup.yml` | FiberCup physical phantom (3 mm, 64 directions, b 1500); denoising, motion and eddy correction off; tracks in the plane (`planar: xy`) |
| `ds000206.yml` | OpenNeuro ds000206 traveling-heads study (2 mm isotropic, multi-site); a physical-unit reference protocol |

### Default

| Config | Role |
|---|---|
| `hinec_default.yml` | Generic full-pipeline fallback: full preprocessing + a general hinec DTI tractography block (cubic + RK4 + ACT). Used when `run_hinec.sh` / `load_config_yaml` get no config. |

## How to run

```bash
# 1. Preprocess ONCE (build the nim) with a dataset config
./bin/run_hinec.sh data/ismrm2015/ismrm2015 ismrm2015.mat config/ismrm2015.yml

# 2. Iterate tractography on the built nim (NO re-preprocess), and score
./bin/run_tractography.sh hinec_csd --score
```

`run_tractography.sh` accepts `config/<name>.yml`, `<name>.yml`, or bare `<name>`, and
defaults its source to the canonical nim in `data/ismrm2015/ismrm2015.mat`.

## Named variant configs vs `--set` (both are fine — this is a research tool)

Two ways to change knobs; use whichever fits. Neither is "more correct":

- **Named variant config** (`<algorithm>_<field>_<variant>.yml`) — for a setup you'll
  *reuse* and want in version control, like the `hinec_dti_*` variants above. Keep it.
- **`--set key=value`** — for a *one-off* sweep, no new file. The run dir is tagged with
  the override so the experiment stays identifiable.

```bash
# one-off sweep — no file needed
for h in 0.5 0.25 0.125; do ./bin/run_tractography.sh hinec_csd --score --set integrator.step=$h; done

# swap the interpolation kernel on any hinec config
./bin/run_tractography.sh hinec_dti --score --set interp_method=cubic
./bin/run_tractography.sh hinec_csd --score --set interpolation.method=spline
```

Rule of thumb: **reuse it → make a `_<variant>` config; one-shot → `--set`.** Nothing is
off-limits — this is a research tool, so keep whatever experimental configs are useful.

## Creating a new config

Copy the nearest one and keep the naming rule (`<algorithm>_<field>[_<variant>]` for
trackers, `<dataset>[_variant]` for datasets):

```bash
cp config/hinec_csd.yml config/hinec_csd_myvariant.yml
# edit; keep 2-space indent, flat key/value
./bin/run_tractography.sh hinec_csd_myvariant --score
```

## Key parameters (quick reference)

```yaml
tractography:
  algorithm: hinec           # hinec | standard | mmf | stitching  (which tracker)
  field: csd                 # dti | csd                  (direction source)
  planar: none               # none | xy | xz | yz        (field dti: track in that plane of the voxel axes; flat phantoms only)
  act: false                 # WM/GM/CSF-constrained tracking (hinec; needs tissue masks)

  # --- integrator: ONE scheme for every tracker ---
  integrator:
    method: rkf45            # euler | rk2 | rk4 | rkf45  (mmf: euler | rk2 | rk4 only)
    step: 0.2                # voxels; fixed step, or initial step for rkf45
    tolerance: 0.02          # rkf45 ONLY - setting it with a fixed-step method is an error
    step_min: 0.02
    step_max: 0.5

  # --- direction shaping ---
  interpolation:
    method: spline           # trilinear (C0) | cubic (C1) | spline (C2)
    upsample: 1              # spatial sampling factor; >1 refines, <1 coarsens

  # --- seeding ---
  seeding:
    density: 8               # seeds/voxel
    fa_min: 0.05
    roi: []                  # JHU indices and/or names, e.g. [41, 42] or [SLF_L]

  # --- termination: arc length, so refining the step cannot truncate tracks ---
  termination:
    fa_min: 0.10
    angle_max: 225           # deg per VOXEL OF ARC (not per step), so the limit
                             # for one step is angle_max * step. Tangents are
                             # sign-aligned, so a measured turn never exceeds 90
                             # deg and any angle_max above 90/step is INERT. 0 disables.
    max_arc: 400             # voxels; max_steps is DERIVED as ceil(max_arc/step)
    min_arc: 15              # voxels

  # --- field: csd only ---
  csd:
    lmax: 4
    max_peaks: 3
    peak_thresh: 0.2
    peak_min_sep: 45

  # --- algorithm: mmf only ---
  mmf:
    mode: adaptive           # transport | reanchor | adaptive
    reanchor_tol: 0.2        # radians; drift of the carried e1 from the data's e1
                             # at which the adaptive mode re-anchors
    hold: march              # march (MMF-4s, the default): coast through
                             # degenerate data instead of reading it
    hold_min: 0.2            # confidence below which the data are degenerate (the tensor CL; with the default
                             # confidence cl_csd the CSD must have two or more peaks there too)
    coast_max: 12            # voxels of arc; a longer coast stops the tract
                             # (default inf: no cap)
    hold_k: 18               # trusted nodes of the buffer the coast starts from (default 18, MMF-4s)
    agree_tol: 0.6           # radians; after a coast, re-anchor only where the data's axis is within
                             # this angle of the heading, and coast on elsewhere (default 0.6, MMF-4s;
                             # inf: always re-anchor)
    follow: none             # inside the zone: none (coast on the buffer, the default) or csd_peaks
                             # (MMF-4c, with confidence csd_peaks: follow the CSD peak nearest the heading where one lies within
                             # follow_tol of it, and coast elsewhere)
    follow_tol: 0.6          # radians; the largest angle between the heading and a peak that is followed
    # exit_tol: 0.5          # obsolete since 2026-11-23: ignored, there is no exit
                             # test (a tract leaving the zone is always re-anchored)
    seed_trusted: true       # true: with hold or march, a seed in the zone is not tracked
    seed_borrow: false       # scheme 3, a trial: true = every seed is tracked; a seed in the zone
                             # borrows heading and curvature from the tracts of the trusted seeds
    seed_follow: false       # every seed is tracked; a seed in the zone reads the data until trusted
    seed_peak: true          # scheme 1 (MMF-4c with seed_follow): such a seed starts on its largest CSD peak
    seed_grace: 0            # voxels of arc from the seed read whatever the confidence
    mask_stop: true          # a tract ends at its last node inside the mask
    fa_stop: true            # a tract ends at its last node before the FA floor (termination.fa_min)
    confidence: cl_csd       # hold confidence: cl_csd (default, MMF-4s: untrusted only where CL < hold_min and 2+ CSD peaks;
                             # the zone of cl where the dataset has no CSD), cl (tensor CL alone), csd_peaks (1 for one
                             # CSD peak, 0 for two or more) or map (the volume in confidence_file)
    peak_ratio: 0.5          # cl_csd and csd_peaks: a peak counts when >= this fraction of the largest (0 = every peak)
    confidence_file: ''      # map only: NIfTI or MAT (variable confidence) on the dataset grid
```

Every key, its type, range and default is generated from the schema
(`src/nim_utils/nim_config_schema.m`) into
[docs/YAML_CONFIG.md](../docs/YAML_CONFIG.md) — that file is the reference, and
this one is the orientation. Configs are validated on load; unknown keys and
retired keys are reported rather than silently accepted.

### Experimental tractlet stitching

`stitching_dti` and `stitching_csd` generate short tractlets and assemble
compatible endpoints. Begin with an ROI;
these presets use eight seeds per voxel and an explicit fragment memory limit.
See [the stitching design](../docs/STITCHING.md).
