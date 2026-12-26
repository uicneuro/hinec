function [tracks, meta] = nim_tractography_mmf(nim, options)
% nim_tractography_mmf: Moving frames tractography on the voxel data (advanceFrame).
%
%   [tracks, meta] = nim_tractography_mmf(nim, options)
%
% The fibre is followed as a curve that carries its own orthonormal frame
% E = (e1; e2; e3), advanced by the connection 1-forms of the data's frame field
% on the direction of travel,
%
%     dx/ds = e1,     dE/ds = Omega E,     Omega_ij = w_ij(e1) = sum_k wij_k e1_k,
%
% with the closed-form exponential step of advanceFrame.m (a rotation of the
% frame together with a circular arc of the position: exact for a planar arc of
% constant curvature at any step size; on a fibre with torsion exact to the
% order of the integrator, since the twist is dropped, see below) and the Lie
% group integrators of order 1, 2 and 4 (Lie-Euler, exponential midpoint, CF4).
% The mathematics and the verification are in the moving-frames test suite
% (Moving Frame Tractography/matlab, doc/MMFtractography_notes.tex); this file only
% connects the scheme to the voxel data of a nim.
%
% THE DATA'S FRAME FIELD AND CONNECTION, FROM THE VOXELS. The principal
% eigenvector is a LINE field (the sign the eigensolver writes per voxel is
% arbitrary), so the direction between voxels is read from the interpolated
% dyadic v1*v1' (sign-invariant, the same six interpolants the hinec tracker
% uses, with the same kernel 'interpolation.method' and the same 'upsample'):
%
%     e1(x)  = principal axis of D(x) = interp(v1 v1'),
%     e2, e3 = a completion of e1 (reference-axis projection; the data's normal
%              plane is arbitrary in DTI, so nothing is read from it),
%     w_1j,k = e_j . d e1/dx_k,  j = 2, 3   (the curvature components)
%     w_23,k = 0                            (the twist is not a datum here)
%
% THE CONNECTION (mmf.connection). 'nodal' (default), the scheme of the moving
% frames notes (Sec. 1, 7: diffvectomf -> Computeconnection -> interpGLL): the
% connection is computed at the nodes (the voxel centres) from the nodal frame
% vector v1 and INTERPOLATED between them with the kernel; see THE NODAL
% CONNECTION below. 'derivative' (the adapter of 2026-10-20, kept to reproduce
% its runs): d e1/dx_k is a central difference of e1 of the interpolated field
% (sign aligned, step 'mmf.gradient_delta' voxels), so the connection is that of
% the field the streamline trackers integrate: with the spline kernel a C2
% field, with cubic or trilinear a field whose derivative jumps at the voxel
% faces (where the exponential step is then only as accurate as any
% integrator on a kinked right-hand side; prefer spline). The scheme runs
% with 'Twist' 'zero' (rotation-minimizing normal plane), so the arbitrary
% completion never enters the position: the step uses only the curvature
% vector (e1 . grad) e1 of the field, expressed in the carried frame through
% the gauge G = E Et' that advanceFrame computes at every evaluation. That
% gauge also absorbs the sign flips of the axial data.
%
% TERMINATION. The connection is returned non-finite wherever a point is
% outside the volume, outside the propagation mask (or the brain mask), below
% the FA floor or without a well-conditioned principal axis. SINCE 2026-11-16
% advanceFrame takes a non-finite connection at a stage of a step as zero and
% TAKES THE STEP (line 945 of advanceFrame.m, maxRot(bad) = NaN, is switched
% off, as in the moving-frames test suite): a tract that leaves the mask, drops
% below the FA floor or meets a point without an axis is no longer stopped
% there but runs on straight along its carried e1, through non-tissue, until it
% re-enters tissue, leaves the volume ('outside') or reaches max_arc. Before,
% advanceFrame stopped it before such a step ('nan', resolved here into fa,
% outside_mask, outside_domain or no_direction by why_stopped, which keeps that
% resolution for an advanceFrame with the line on). Only a last node that lies
% outside tissue is dropped here; the earlier nodes of such a run stay in the
% track. Leaving the volume stops a tract; the cut boundary point is dropped.
% With mmf.hold, SINCE 2026-11-24 non-tissue (confidence NaN) counts as the
% zone: the tract coasts (hold) or marches (march) through it on its buffer
% instead of running straight, its nodes there do not enter the buffer, they
% count towards coast_max and are reported as coasted, and where the tract
% re-enters tissue it is always re-anchored (only angle_max limits that snap,
% nothing with angle_max <= 0). Until then the zero connection of non-tissue
% entered the buffer, so that a coast after such a run held a reduced or zero
% curvature, and a coast leaving the zone into non-tissue ran on straight
% (its coast_max count restarting). Without mmf.hold the run is straight.
% SINCE 2026-11-27 the mask stops the tract again (mmf.mask_stop, default true):
% each half ends at its last node inside the propagation mask (or the brain
% mask), termination 'outside_mask'. The tracking is causal, so this is the
% tract that a stop at the mask would give; points without an axis are still no
% stop inside the mask (the FA floor: mmf.fa_stop, below). mmf.mask_stop false gives the tracker
% of 2026-11-16 to 2026-11-26, whose tracts left the brain and ended outside
% every bundle (ISMRM 2015: MMF-4a F1 0 on 2026-11-26).
% SINCE 2026-12-01 the FA floor stops the tract again (mmf.fa_stop, default
% true): each half ends at its last node before the first one whose
% interpolated FA is below termination.fa_min (or not finite), termination
% 'fa', where the hinec tracker stops and where this one stopped until
% 2026-11-16. It is the same cut of the finished half as the mask stop, and it
% is the tract a stop there would give for the same reason. From 2026-11-16 to
% 2026-11-30 a tract crossed such stretches inside the mask (straight, or on
% its buffer with mmf.hold) and went on in whatever tissue lay beyond: on
% ISMRM 2015, 35 to 56% of the arc lay beyond the first node below the floor
% (F1 0.25 to 0.32 on the same seeds, against 0.46 to 0.48 for the same tracts
% cut there and 0.41 to 0.42 for the hinec tracker; 2026-12-01). mmf.fa_stop
% false gives the tracker of 2026-11-27 to 2026-11-30. A point without an axis
% is still no stop. advanceFrame.m's own help still describes the 'nan' stop (the
% file is the suite's). The angle
% limit termination.angle_max (degrees per voxel of arc; through
% nim_angle_limit it is min(angle_max*h, 90) degrees per step, none for
% angle_max <= 0) is advanceFrame's 'MaxTurn', applied to the rotation
% h*|kappa| of a step and to the turn of the heading as the data see it: the
% data's e1 at the end of a step against the heading at its start, in every
% mode (in the re-anchoring modes the turn the snap to the data would realise,
% which could otherwise bypass angle_max; in transport mode the data's
% disagreement with the carried heading). Unlike the streamline trackers,
% whose sign-aligned turn cannot exceed 90 degrees, the 90 degree ceiling is a
% real cap here; angle_max <= 0 keeps a ceiling of pi per step at singular
% data, reported as 'no_direction'. The curvature of the
% interpolated principal-axis field is large wherever the dyadic is nearly
% degenerate (crossings, planar regions), so angle_max stops more half-tracks
% there than the node-to-node angle test of the streamline trackers does.
%
% DEGENERATE DATA (mmf.hold). In a voxel where two bundles cross, the tensor
% is a pancake and its principal axis means nothing, so reading the connection
% there turns the tract into the other bundle or stops it on angle_max.
% 'hold' (MMF-4h) and 'march' (MMF-4s) are advanceFrame's hold scheme: in the
% zone where the confidence is below mmf.hold_min the tract coasts, on the mean
% connection of its last mmf.hold_k trusted nodes (held) or on that curvature
% and fan-out marched by the flatness law of the connection (marched), and on
% leaving the zone it is always re-anchored on the data, in the adaptive and
% reanchor modes (the exit test of mmf.exit_tol, which stopped a tract whose
% heading disagreed with the data there, 'exit', is obsolete since 2026-11-23:
% the key is accepted and ignored, with the warning mmf:obsoleteExitTol when it
% is finite); a coast longer than mmf.coast_max stops, 'coast' (Inf by default,
% no cap); a
% marched coast that reaches the focus of its fan stops, 'focus').
% With mmf.follow csd_peaks (2026-12-03; default none; with 'march' and mmf.confidence
% csd_peaks this is MMF-4c, named on 2026-12-04) a tract in the zone does
% not coast blind where the CSD has a peak along its way: at every node of the
% zone the frame is turned onto the CSD peak nearest its heading, when that peak
% lies within mmf.follow_tol of it, and the step from such a node takes the
% curvature of the peak field instead of the buffer's, where a peak qualifies at
% the end of the step too (advanceFrame 'Guide', peak_guide_at); where no peak
% qualifies the tract coasts as before. The node
% stays a node of the zone (coasted, not in the buffer, the tensor not read);
% meta.mmf.guided_fraction is the share of the steps that end at such a node. With
% mmf.agree_tol (2026-12-02; default 0.6 rad since 2026-12-04, Inf = off) a tract coming out of the zone is
% re-anchored only where the data's axis is within that angle of its heading
% (advanceFrame 'AgreeTol'): where it is not, the coast goes on through the
% trusted data, unread, until a trusted node where they agree. The tensor axis
% of a trusted place can follow the other bundle: in the lower crossing of the
% FiberCup phantom 14 of the 48 voxels of the exact crossing region have one CSD
% peak, so are trusted with mmf.confidence csd_peaks, and in 12 of them the
% axis lies along bundles 5 to 7; a tract of bundle 2 re-anchored there turned
% by 62 to 64 degrees at that one node, and another third of the turns were
% re-anchorings in an arm of bundles 5 to 7 after a coast that had bent
% (2026-12-02). Unlike the retired exit test this stops nothing. With
% mmf.confidence cl the confidence
% is the linear shape CL = (lambda_1 - lambda_2)/lambda_1 of the voxel tensors,
% interpolated linearly and eroded by mmf.hold_guard voxels, see confidence_at.
% With mmf.confidence csd_peaks (2026-11-27) it is instead 1 in a voxel with one
% CSD peak and 0 in a voxel with two or more (NaN with none; a peak counts when
% its weight is at least mmf.peak_ratio times the largest, every peak with 0),
% interpolated and eroded the same way; nim_field provisions the peaks.
% With mmf.confidence cl_csd (2026-12-09, the default and the zone of MMF-4s
% since that day) a point is untrusted only where both say
% so: the zone is the overlap of the zone of cl and the zone of csd_peaks, each
% read exactly as when it is the only confidence (interpolated and eroded on its
% own; confidence_at returns the larger of the two). A seed is therefore tracked
% when cl or csd_peaks would track it. Without the CSD the zone is that of cl:
% in a voxel without a peak CL decides, and for a dataset without CSD peaks at
% all the tracker takes mmf.confidence cl and says so (warning mmf:noCsd;
% meta.mmf.confidence is then 'cl' and meta.mmf.confidence_asked 'cl_csd').
% With mmf.confidence cp (2026-12-16, a trial, off by default) the zone is where
% the tensor is planar: the confidence is 0 in a voxel whose planar shape
% CP = (lambda_2 - lambda_3)/lambda_1 (Westin) is above mmf.cp_thresh (default
% 0.04) and 1 elsewhere, interpolated and eroded like the others. The tensor of
% two bundles that cross is a pancake (CP high), that of a single bundle of low
% anisotropy is not, which CL cannot tell apart. The CSD is not read for the
% zone; nim_field still provisions the peaks for the zone seeds and the pull of
% MMF-4s (mmf.seed_highest_peak, mmf.coast_pull).
% With mmf.zone_min_cluster > 0 (2026-12-16, a trial, default 0 = off) the zone
% voxels of any confidence are split into clusters of face neighbours (within
% each plane with tractography.planar) and a cluster of fewer voxels is trusted.
% The confidence is NaN outside tissue, which advanceFrame takes for no data and,
% since 2026-11-24, counts as the zone: the tract crosses a slab of non-tissue on
% its buffer (see TERMINATION; from 2026-11-16 it crossed it straight, and before
% that the volume, the mask and the FA floor stayed stops inside the zone). A seed in
% the zone has no trusted node and would coast straight along the axis of the
% filled field. Such a seed is NOT tracked by default (mmf.seed_trusted true):
% it is skipped as 'zone' (its confidence, read as the scheme reads it at a node,
% finite and below mmf.hold_min: advanceFrame's own test of a first node; the
% erosion also takes the seeds within about mmf.hold_guard of the zone). Seed
% where the fibres are coherent: at a seed in the zone the blended data give the
% march a wrong curvature, fan-out and heading, and none of the remedies tried in
% the 2-D crossing tests of the moving-frames suite (a grace, following the data
% until the first trusted node, a pointwise confidence along the seed walls)
% matched seeding in trusted data (2026-11-26). With mmf.seed_trusted false
% (the default on 2026-11-25 only) such a seed is tracked, optionally with a
% GRACE: each half-track reads the data for mmf.seed_grace voxels of arc from the
% seed (default 0 = none) whatever the confidence (advanceFrame 'SeedGrace'): the
% connection is read there, the frame re-anchored as in trusted data, and those
% nodes fill the buffer (a grace node whose own confidence is below the floor
% gives no sigma); beyond the grace the scheme applies by the confidence, so that
% the coast or march through the zone starts from the seed's own data instead of
% a straight line. Non-tissue (NaN) stays untrusted in the grace. The grace
% applies to every seed, so a seed within mmf.seed_grace of the zone also reads
% it there. With seed_trusted false and seed_grace 0 a seed in the zone coasts
% straight (where that axis ties, it is skipped as 'no_direction'). In the 2-D crossing tests of the moving-frames suite the
% wall seeds with a grace of 0.25 box gave a mean largest MMF-4s error of 1.55 boxes
% over 15 cases, against 3.84 without the grace; longer graces did worse (1.85 at
% 0.5, 3.41 at 1), since they read the blend of the two bundles longer. The trusted nodes must not
% read the zone either, and they would, through the kernel (the spline is
% global, and the jump of the axis at the edge of a zone rings over several
% voxels) and through the stencil of the nodal connection (two voxels), which
% puts an error of 1/voxel into the held connection. So the axis of the voxels
% of the zone is first replaced by the one of the trusted voxels around them
% (fill_axis), a voxel outside the zone takes its differences from voxels outside
% it (zone_free_difference), and the nodal tensor is continued into the zone in the
% same way (fill_zone), the last two for the nodal connection only.
%
% TRACKING IN A PLANE (tractography.planar xy | xz | yz; a flat phantom). Step 2
% (nim_field) has taken the component along the normal of the plane out of the
% principal axis, so e1 lies in the plane everywhere. A step in the data then
% stays in the plane by itself: it turns the frame by the connection along e1,
% w_1j(e1) = e_j . (e1 . grad) e1, an in-plane derivative of an in-plane vector.
% A coast does not. advanceFrame marches the held curvature a = (Omega_12,
% Omega_13) with the transverse block B_pq = e_p . d e1/d e_q of the buffer,
% a = (I + tau B_0)^-T a_0, and with e_2 the normal and e_3 in the plane the
% entry B_32 = e_3 . d e1/d(normal), the change of the in-plane direction from
% slice to slice (voxel noise in a phantom), gives Omega_12 = -tau B_32 a_3 / u:
% an in-plane curvature turned out of the plane. With a plane the connection
% therefore has no derivative along the normal (connection_nodal, connection_at).
% Then B has no row or column across the plane, the marched curvature stays in
% the plane, Omega_13 = a_3 / (1 + tau B_33), which is the planar march of the
% suite (Omega_0 / u, u = 1 + sigma_0 tau) at the height of the tract, and a
% tract keeps the coordinate of its seed along the normal, in the data and in a
% coast. In the FiberCup runs of 2026-12-01 without this, 5 to 13% of the
% tracts of MMF-4s still moved by more than half a voxel in height while they
% coasted, and 1 to 3% of its half-tracks ended at the top or bottom of the
% three slices.
%
% OPTIONS READ (all defaulted and validated by nim_config_schema; see
% docs/YAML_CONFIG.md)
%   field              'dti' only. CSD peaks need the incoming tangent to
%                      choose a peak, and the connection handles of
%                      advanceFrame are functions of position alone.
%   planar             'none' (default) | 'xy' | 'xz' | 'yz': the plane step 2
%                      (nim_field) has put the principal axis into; the
%                      connection then has no derivative along its normal (see
%                      TRACKING IN A PLANE)
%   integrator         'euler' | 'rk2' | 'rk4' -> Lie group order 1 | 2 | 4.
%                      'rkf45' has no counterpart (the exponential step has no
%                      embedded error estimate) and is rejected.
%   step_size          h, the arc length of a step in voxels (fixed)
%   interp_method, upsample
%                      kernel and spatial sampling of the dyadic field, as hinec
%   mmf_mode           'transport' | 'reanchor' | 'adaptive' (advanceFrame 'Mode')
%   mmf_reanchor_tol   drift tolerance of the adaptive mode, radians (default 0.2)
%   mmf_gradient_delta central-difference step for d e1/dx_k, voxels
%   mmf_hold           'none' | 'hold' | 'march' (default 'march', MMF-4s; needs nim.eval), and for those
%   mmf_hold_min, mmf_hold_k, mmf_hold_guard,
%   mmf_coast_max      the confidence floor, the buffer, the erosion radius and the
%                      longest coast (default Inf: no cap)
%   mmf_agree_tol      with mmf_hold, radians (default 0.6 since 2026-12-04; Inf = no test): a tract
%                      coming out of the zone is re-anchored only where the
%                      data's axis is within this angle of its heading, and
%                      coasts on through the trusted data elsewhere (2026-12-02)
%   mmf_follow         with mmf_hold, 'none' (default) | 'csd_peaks' (2026-12-03): in the
%                      zone the tract follows the CSD peak nearest its heading where
%                      one lies within mmf_follow_tol (radians, default 0.6) of it,
%                      and coasts elsewhere (advanceFrame 'Guide', 'GuideTol'); needs
%                      nim.peaks, nim.npeaks and nim.peak_w; the peaks that count are
%                      those of mmf_peak_ratio
%   mmf_exit_tol,      obsolete since 2026-11-23, accepted and ignored (a warning
%   mmf_exit_delay     when finite, resp. nonzero): there is no exit test and no
%                      coast beyond the zone
%   mmf_seed_trusted   with mmf_hold, a seed in the zone is not tracked (default
%                      true; false, the default on 2026-11-25 only: it is
%                      tracked, with the grace)
%   mmf_mask_stop      true (default, 2026-11-27): a half ends at its last node
%                      inside the propagation mask ('outside_mask'); false: it
%                      runs on through non-tissue (2026-11-16 to 2026-11-26)
%   mmf_fa_stop        true (default, 2026-12-01): a half ends at its last node
%                      before the first one whose interpolated FA is below
%                      termination_fa ('fa'); false: it crosses such stretches
%                      inside the mask (2026-11-16 to 2026-11-30)
%   mmf_confidence     with mmf_hold, 'cl_csd' (default since 2026-12-09, the
%                      zone of MMF-4s): CL of the tensor and the CSD peak count,
%                      the larger of the two at every point, so the zone is the
%                      overlap of the zones of cl and csd_peaks; without
%                      nim.npeaks and nim.peak_w it is 'cl', with the warning
%                      mmf:noCsd; 'cl' (CL of the tensor alone, the default
%                      until then); 'csd_peaks' (1 for one CSD peak, 0 for two
%                      or more; needs nim.npeaks and nim.peak_w); and
%                      mmf_peak_ratio (with cl_csd and csd_peaks: a peak counts
%                      when its weight is at least this fraction of the largest;
%                      default 0.5 since 2026-12-09, 0 = every peak);
%                      'cp' (2026-12-16): 0 where the planar shape
%                      CP = (lambda_2 - lambda_3)/lambda_1 of the tensor is above
%                      mmf_cp_thresh (default 0.04), 1 elsewhere;
%                      'map' (2026-11-27): the volume in mmf_confidence_file
%                      (NIfTI, or MAT with a variable 'confidence'), on the
%                      dataset grid, e.g. 1 = trusted, 0 = a known crossing
%   mmf_zone_min_cluster  with mmf_hold: zone clusters (face neighbours, within
%                      each plane with planar) of fewer voxels are trusted
%                      (2026-12-16; default 0 = off)
%   mmf_seed_highest_peak  with mmf_hold and mmf_follow none, true = MMF-4s from every seed
%                      (2026-12-09): every seed is tracked; a seed in trusted data
%                      is tracked by the scheme as usual; a seed in the zone starts
%                      on the largest CSD peak of its voxel and follows, node by
%                      node, the largest CSD peak within follow_tol of its heading
%                      (advanceFrame 'Guide', highest_peak_guide_at) until its
%                      first trusted node, and the scheme applies from there; a
%                      tract that reaches trusted data and enters the zone again
%                      coasts on its buffer ('GuideFollowOnly'). Where no peak lies
%                      within follow_tol it reads the data (as seed_follow).
%                      Needs the CSD peaks; default false
%   mmf_seed_follow    with mmf_hold, true = every seed is tracked (whatever
%                      mmf_seed_trusted) and a seed in the zone reads the data
%                      like MMF-4a until its first trusted node (advanceFrame
%                      'SeedFollow', 2026-12-08; default false)
%   mmf_seed_grace     with mmf_hold, voxels of arc from the seed over which each
%                      half-track reads the data whatever the confidence (default
%                      0 = none; with seed_trusted false a seed in the zone then
%                      coasts straight)
%   angle_thresh       degrees of turning per VOXEL OF ARC (nim_angle_limit),
%                      applied as advanceFrame's 'MaxTurn', see above
%   max_arc            arc length followed from the seed in each direction
%                      (max_steps * step_size when absent, legacy calls)
%   termination_fa, min_length, seed_mask, seed_density, seed_strategy,
%   propagation_mask, trace, trace_max                      as for hinec
%   ACT masks (wm/gm/csf) are not used by this tracker.
%
% OUTPUT (the tracker contract, docs/TRACKER_INTERFACE.md)
%   tracks  cell {T x 1}; tracks{t} is N x 3, [backward half, reversed; seed;
%           forward half], integration nodes only, arc length >= min_length
%   meta    seed_index (1 x T), seed_points (T x 3), n_seeds;
%           termination: reason/count over the half-tracks of the live seeds
%           (max_arc, angle, outside, no_direction, and with mmf.hold coast
%           and focus; exit no longer occurs since 2026-11-23; empty when no seed is alive; fa, outside_mask and
%           outside_domain no longer occur since 2026-11-16, see TERMINATION);
%           mmf: the scheme settings (confidence is the one in effect and
%           confidence_asked the one of the options: they differ where cl_csd
%           fell back on cl for want of CSD peaks), zone_fraction (the share of the tissue voxels
%           below mmf.hold_min, before the erosion), reanchored_fraction and
%           coasted_fraction of the steps, coasted_on_fraction (the share of
%           the steps that end at a trusted node where the coast went on
%           because the data disagreed with the heading, mmf.agree_tol; they
%           count in coasted_fraction too), guided_fraction (the share of the
%           steps that end at a node of the zone where the tract follows a CSD
%           peak, mmf.follow; they count in coasted_fraction too), seeds_alive, and seeds_skipped
%           (reason/count of the seeds outside
%           the volume or the mask, below the FA floor or without a direction,
%           and with mmf.hold and mmf.seed_trusted of those in the zone, 'zone');
%           trace (debug.trace): per traced seed, forward/backward records with
%           the fields the hinec tracker writes - pos, dir (the carried e1),
%           fa (interpolated), h, chord, turn (degrees: the rotation of the
%           step starting at the node), flip (always false: the gauge absorbs
%           the sign flips), n_steps, termination - plus drift (angle to the
%           data's e1), reanchored, kappa, s (arc length), coasted, guided
%           (mmf.follow) and confidence (NaN without mmf.hold); nim_track_diagnose reads them.
%           A skipped seed has a zero-step record with its reason.
%
% Requires advanceFrame.m, nim_seed_offsets.m, nim_angle_limit.m.

dims = size(nim.FA);
h    = options.step_size;
o    = @(f, d) getdef(options, f, d);

% ---- options ---------------------------------------------------------------
fld_name = lower(char(string(o('field', 'dti'))));
if ~strcmp(fld_name, 'dti')
    error('mmf:field', ['nim_tractography_mmf: field ''%s'' is not supported. The connection handles of ' ...
        'advanceFrame are functions of position alone, and selecting a CSD peak needs the incoming ' ...
        'tangent; run field: dti, or use the hinec tracker for CSD.'], fld_name);
end
% Tracking in a plane (tractography.planar): the connection has no derivative along the normal
% of the plane, so that a coast stays in the plane as a step in the data does (see the header).
plane = lower(char(string(o('planar', 'none'))));
if ~any(strcmp(plane, {'none', 'xy', 'xz', 'yz'}))
    error('mmf:planar', 'nim_tractography_mmf: tractography.planar must be none, xy, xz or yz, not ''%s''.', plane);
end
normal    = find(strcmp(plane, {'yz', 'xz', 'xy'}));       % the voxel axis along the normal of the plane; empty for none
conn_axes = setdiff(1:3, normal);                          % the axes along which the connection is differentiated
integ = lower(char(string(o('integrator', 'rk4'))));
switch integ
    case 'euler', order = 1;
    case 'rk2',   order = 2;
    case 'rk4',   order = 4;
    case 'rkf45'
        error('mmf:integrator', ['nim_tractography_mmf: integrator rkf45 has no moving-frames ' ...
            'counterpart (the exponential step carries no embedded error estimate). Use euler, rk2 or rk4.']);
    otherwise
        error('mmf:integrator', 'nim_tractography_mmf: unknown integrator ''%s''.', integ);
end
mode  = lower(char(string(o('mmf_mode', 'adaptive'))));
rtol  = o('mmf_reanchor_tol', 0.2);    % the schema default (tractography.mmf.reanchor_tol)
delta = o('mmf_gradient_delta', 1e-3);
conn  = lower(char(string(o('mmf_connection', 'nodal'))));
if ~any(strcmp(conn, {'nodal', 'derivative'}))
    error('mmf:connection', 'nim_tractography_mmf: mmf.connection must be nodal or derivative, not ''%s''.', conn);
end
hold_mode = lower(char(string(o('mmf_hold', 'march'))));   % MMF-4s is the default (tractography.mmf.hold)
if ~any(strcmp(hold_mode, {'none', 'hold', 'march'}))
    error('mmf:hold', 'nim_tractography_mmf: mmf.hold must be none, hold or march, not ''%s''.', hold_mode);
end
use_hold = ~strcmp(hold_mode, 'none');
if use_hold && (~isfield(nim, 'eval') || isempty(nim.eval))
    error('mmf:hold', 'nim_tractography_mmf: mmf.hold needs the eigenvalues nim.eval for the confidence of the data.');
end
hold_min   = o('mmf_hold_min', 0.2);
% exit_tol   = o('mmf_exit_tol', Inf);                     % obsolete 2026-11-23: no exit test, whatever the value
if use_hold && isfinite(o('mmf_exit_tol', Inf))
    warning('mmf:obsoleteExitTol', ['nim_tractography_mmf: tractography.mmf.exit_tol (%g) is obsolete since 2026-11-23 ' ...
            'and ignored: a tract leaving the zone is always re-anchored.'], o('mmf_exit_tol', Inf));
end
hold_k     = o('mmf_hold_k', 18);                         % the schema default (tractography.mmf.hold_k; 3 until 2026-12-04)
if use_hold && (hold_k < 1 || hold_k ~= round(hold_k))
    error('mmf:hold', 'nim_tractography_mmf: tractography.mmf.hold_k must be a positive integer, not %g.', hold_k);
end
hold_guard = o('mmf_hold_guard', 0.5);
coast_max  = o('mmf_coast_max', Inf);                      % Inf: no cap of the coast
agree_tol  = o('mmf_agree_tol', 0.6);                      % the schema default (tractography.mmf.agree_tol, 2026-12-02; Inf until 2026-12-04 = a tract leaving the zone is always re-anchored)
if ~(isnumeric(agree_tol) && isscalar(agree_tol) && isreal(agree_tol) && agree_tol >= 0)
    error('mmf:hold', 'nim_tractography_mmf: tractography.mmf.agree_tol must be a number >= 0 (radians; Inf = no test).');
end
follow = lower(char(string(o('mmf_follow', 'none'))));     % what a tract follows in the zone (tractography.mmf.follow, 2026-12-03)
if ~any(strcmp(follow, {'none', 'csd_peaks'}))
    error('mmf:follow', 'nim_tractography_mmf: tractography.mmf.follow must be none or csd_peaks, not ''%s''.', follow);
end
follow_tol = o('mmf_follow_tol', 0.6);                     % the schema default (tractography.mmf.follow_tol)
if ~(isnumeric(follow_tol) && isscalar(follow_tol) && isreal(follow_tol) && follow_tol >= 0)
    error('mmf:follow', 'nim_tractography_mmf: tractography.mmf.follow_tol must be a number >= 0 (radians).');
end
use_follow = use_hold && strcmp(follow, 'csd_peaks');
% exit_delay = o('mmf_exit_delay', 0);                     % obsolete 2026-11-23: no coast beyond the zone, whatever the value
if use_hold && o('mmf_exit_delay', 0) ~= 0
    warning('mmf:obsoleteExitDelay', ['nim_tractography_mmf: tractography.mmf.exit_delay (%g) is obsolete since 2026-11-23 ' ...
            'and ignored: the coast ends at the first trusted node beyond the zone.'], o('mmf_exit_delay', 0));
end
seed_trusted = logical(o('mmf_seed_trusted', true));   % the schema default (tractography.mmf.seed_trusted; false on 2026-11-25 only)
mask_stop    = logical(o('mmf_mask_stop', true));       % the schema default (tractography.mmf.mask_stop, 2026-11-27)
fa_stop      = logical(o('mmf_fa_stop', true));         % the schema default (tractography.mmf.fa_stop, 2026-12-01)
fa_ext       = double(o('mmf_fa_ext', 0));              % 2026-12-26 (trial): arc in voxels kept past the FA floor at the ends; 0 = off
fa_ext_min   = double(o('mmf_fa_ext_min', 0));          % the lower floor that still ends that extension
if ~(isscalar(fa_ext) && isreal(fa_ext) && fa_ext >= 0 && isscalar(fa_ext_min) && isreal(fa_ext_min) && fa_ext_min >= 0)
    error('mmf:faExt', 'nim_tractography_mmf: tractography.mmf.fa_ext and fa_ext_min must be numbers >= 0.');
end
n_ext = 0; n_ext_nodes = 0;                            % halves extended past the floor, and their extra nodes
confidence   = lower(char(string(o('mmf_confidence', 'cl_csd'))));   % the schema default (tractography.mmf.confidence, 2026-11-27; cl_csd since 2026-12-09, cl from 2026-12-04)
if ~any(strcmp(confidence, {'cl', 'csd_peaks', 'cl_csd', 'cp', 'map'}))
    error('mmf:confidence', 'nim_tractography_mmf: mmf.confidence must be cl, csd_peaks, cl_csd, cp or map, not ''%s''.', confidence);
end
confidence_file = char(string(o('mmf_confidence_file', '')));   % with mmf.confidence map (2026-11-27)
if use_hold && strcmp(confidence, 'map') && isempty(confidence_file)
    error('mmf:confidence', 'nim_tractography_mmf: mmf.confidence map needs tractography.mmf.confidence_file (a NIfTI or MAT volume on the dataset grid).');
end
peak_ratio   = o('mmf_peak_ratio', 0.5);                 % the schema default (tractography.mmf.peak_ratio; 0 until 2026-12-09)
if ~(isnumeric(peak_ratio) && isscalar(peak_ratio) && isreal(peak_ratio) && peak_ratio >= 0 && peak_ratio <= 1)
    error('mmf:confidence', 'nim_tractography_mmf: tractography.mmf.peak_ratio must be a number in [0, 1].');
end
cp_thresh    = o('mmf_cp_thresh', 0.04);                 % the schema default (tractography.mmf.cp_thresh, 2026-12-16): with mmf.confidence cp the zone is where the planar shape CP is above it
if ~(isnumeric(cp_thresh) && isscalar(cp_thresh) && isreal(cp_thresh) && cp_thresh >= 0 && cp_thresh <= 1)
    error('mmf:confidence', 'nim_tractography_mmf: tractography.mmf.cp_thresh must be a number in [0, 1].');
end
cp_thresh = double(cp_thresh);
confidence_asked = confidence;
has_peaks = isfield(nim, 'npeaks') && ~isempty(nim.npeaks) && isfield(nim, 'peak_w');
if use_hold && strcmp(confidence, 'cl_csd') && ~has_peaks
    % Without the CSD the combined zone is the zone of CL (Sehun, 2026-12-09: "If there is no CSD, then
    % use the CL zone."), as it is voxel by voxel where the CSD has no peak. cl_csd is the default, so a
    % dataset whose peaks cannot be had (no diffusion signal to fit them from) is tracked, not refused.
    warning('mmf:noCsd', ['nim_tractography_mmf: mmf.confidence cl_csd and this dataset has no CSD peaks (nim.npeaks, nim.peak_w; ' ...
            'nim_field provisions them from tractography.csd.* where the dataset has the diffusion signal): ' ...
            'the zone is that of the tensor CL alone, as with mmf.confidence cl.']);
    confidence = 'cl';
end
if use_hold && strcmp(confidence, 'csd_peaks') && ~has_peaks
    error('mmf:confidence', ['nim_tractography_mmf: mmf.confidence ' confidence ' needs the CSD peaks nim.npeaks and nim.peak_w ' ...
          '(provisioned by nim_field from tractography.csd.*).']);
end
if use_follow && ~(isfield(nim, 'peaks') && ~isempty(nim.peaks) && isfield(nim, 'npeaks') && ~isempty(nim.npeaks) && isfield(nim, 'peak_w'))
    error('mmf:follow', ['nim_tractography_mmf: mmf.follow csd_peaks needs the CSD peaks nim.peaks, nim.npeaks and nim.peak_w ' ...
          '(provisioned by nim_field from tractography.csd.*).']);
end
seed_grace   = o('mmf_seed_grace', 0);                  % the schema default (tractography.mmf.seed_grace; 0.25 on 2026-11-25 only)
if ~(isnumeric(seed_grace) && isscalar(seed_grace) && isreal(seed_grace) && seed_grace >= 0 && isfinite(seed_grace))
    error('mmf:hold', 'nim_tractography_mmf: tractography.mmf.seed_grace must be a finite number >= 0 (voxels).');
end
seed_follow  = logical(o('mmf_seed_follow', false));    % the schema default (tractography.mmf.seed_follow, 2026-12-08)
seed_borrow  = logical(o('mmf_seed_borrow', false)) && use_hold;   % scheme 3, a trial (tractography.mmf.seed_borrow, 2026-12-08; default false)
if seed_borrow, seed_follow = true; end                 % the seeds without a tract nearby follow the data as with seed_follow
if use_hold && seed_follow
    if seed_grace > 0
        error('mmf:hold', 'nim_tractography_mmf: tractography.mmf.seed_grace > 0 does not go with mmf.seed_follow or mmf.seed_borrow.');
    end
    seed_trusted = false;                               % every seed is tracked: those in the zone follow the data until their first trusted node
end
seed_highest = logical(o('mmf_seed_highest_peak', false)) && use_hold;   % MMF-4s from every seed (tractography.mmf.seed_highest_peak; 2026-12-09, the HINEC default since 2026-12-14); false here so that a hand-built option struct keeps the trusted seeds
seed_fill    = false;                                   % mmf.seed_fill_buffer (2026-12-10), read below
has_pk = isfield(nim, 'peaks') && ~isempty(nim.peaks) && isfield(nim, 'npeaks') && ~isempty(nim.npeaks) && isfield(nim, 'peak_w');   % the CSD peaks a tract can follow or be pulled toward
if seed_highest && use_follow                           % MMF-4c (follow csd_peaks) is another scheme: it keeps its own seeds
    fprintf('nim_tractography_mmf: mmf.seed_highest_peak is ignored with mmf.follow csd_peaks (MMF-4c)\n');
    seed_highest = false;
end
if seed_highest && ~has_pk                           % no CSD peaks: the seeds in trusted data only, as before 2026-12-14
    warning('mmf:noCsdSeeds', ['nim_tractography_mmf: mmf.seed_highest_peak needs the CSD peaks nim.peaks, nim.npeaks and nim.peak_w ' ...
            '(provisioned by nim_field from tractography.csd.*); without them only the seeds in trusted data are tracked.']);
    seed_highest = false;
end
if seed_highest
    if seed_borrow
        error('mmf:hold', 'nim_tractography_mmf: tractography.mmf.seed_highest_peak does not go with mmf.seed_borrow (set seed_highest_peak false).');
    end
    if seed_grace > 0
        error('mmf:hold', 'nim_tractography_mmf: tractography.mmf.seed_grace > 0 does not go with mmf.seed_highest_peak (set seed_highest_peak false).');
    end
    seed_fill = logical(o('mmf_seed_fill_buffer', false));   % the start of a zone seed (2026-12-10): follow only until the buffer is full, then coast
    seed_follow  = true;                                % every seed is tracked; those in the zone follow the largest peak until trusted data
    seed_trusted = false;
end
coast_pull = double(o('mmf_coast_pull', 0));            % 2026-12-14 (Sehun "implement 1 to MMF-4s"): the coast pulled toward the CSD peak nearest its heading, a fraction per voxel of arc; 0 = none. The schema default is 0.25; 0 here so that a hand-built option struct keeps the plain coast
if ~(isscalar(coast_pull) && coast_pull >= 0 && coast_pull <= 1)
    error('mmf:hold', 'nim_tractography_mmf: mmf.coast_pull must lie in [0, 1].');
end
zone_min_cluster = double(o('mmf_zone_min_cluster', 0));   % 2026-12-16 (Sehun "Give a try for 1"): zone clusters of fewer voxels are trusted; 0 = off (the default)
if ~(isnumeric(zone_min_cluster) && isscalar(zone_min_cluster) && isreal(zone_min_cluster) && zone_min_cluster >= 0)
    error('mmf:zoneMinCluster', 'nim_tractography_mmf: tractography.mmf.zone_min_cluster must be a number >= 0.');
end
if ~use_hold || use_follow, coast_pull = 0; end     % MMF-4c follows the peak in the zone already; MMF-4a has no coast
if coast_pull > 0 && ~has_pk
    warning('mmf:noCsdPull', 'nim_tractography_mmf: mmf.coast_pull needs the CSD peaks; without them the coast is not pulled.');
    coast_pull = 0;
end
seed_peak    = (logical(o('mmf_seed_peak', true)) && use_hold && seed_follow && use_follow) || seed_highest;   % scheme 1 of MMF-4c (tractography.mmf.seed_peak, 2026-12-08); the start of MMF-4s from a zone seed
maxTurn = deg2rad(nim_angle_limit(options.angle_thresh, h));   % min(angle_max*h, 90) deg per step; Inf disables
angle_off = ~isfinite(maxTurn);
if angle_off
    % The criterion is switched off, but a singular connection (|kappa| ~ 1/delta where a stage lands
    % on a jump of e1: a crossing, a degenerate dyadic) would rotate the frame by an arbitrary angle
    % in one exponential step and the tract would retrace itself. A step turning by more than half a
    % turn is never resolved data, so a ceiling of pi stays; such a stop is reported as 'no_direction'.
    maxTurn = pi;
end
if o('mmf_max_turn', 0) > 0                     % the notes' MaxTurn, radians per step
    maxTurn = o('mmf_max_turn', 0); angle_off = false;
end
smax  = o('max_arc', o('max_steps', 1000) * h);
min_length     = o('min_length', 0);
termination_fa = options.termination_fa;
act_given = ~isempty(o('wm_mask', [])) || ~isempty(o('gm_mask', [])) || ~isempty(o('csf_mask', []));
if act_given
    fprintf('MMF: ACT masks are present but not used by this tracker (termination by FA, mask and volume).\n');
end

% ---- the field: interpolated dyadic, FA, masks (as the hinec tracker) ---------
switch lower(char(string(o('interp_method', 'trilinear'))))
    case 'cubic',  kernel = 'cubic';
    case 'spline', kernel = 'spline';
    otherwise,     kernel = 'linear';
end
prop = o('propagation_mask', []);
if ~isempty(prop)
    prop = logical(prop > 0);
elseif isfield(nim, 'mask') && ~isempty(nim.mask)
    prop = logical(nim.mask > 0.5);
else
    prop = true(dims);
end
% The confidence of mmf.hold, a stop test like FA and so linear and on the voxel grid whatever
% 'upsample' does to the field. NaN where there is no data: a tensor that was not fitted (eval
% [0 0 0] at the mask edge), a voxel outside the mask or below the FA floor, whose tensor the
% tract never reads.
n_cleaned = 0;
CLI = []; TSI = []; CLI2 = []; TSI2 = []; probes = zeros(0, 3); PK = []; PW = [];
if use_hold
    L  = sort(double(nim.eval), 4, 'descend');
    if use_follow || seed_highest || coast_pull > 0   % mmf.follow csd_peaks (2026-12-03), mmf.seed_highest_peak (2026-12-09): the peaks of the tissue voxels a tract may follow
        PK = peak_table(nim, peak_ratio, L(:, :, :, 1) > 0 & prop & double(nim.FA) >= termination_fa, normal);
        PW = reshape(double(nim.peak_w), [], size(PK, 2));   % their weights (NaN where the peak does not count)
        PW(~isfinite(PK(:, :, 1))) = NaN;
    end
    if strcmp(confidence, 'csd_peaks')             % mmf.confidence csd_peaks (2026-11-27): 1 for one peak, 0 for two or more
        CL = csd_peak_confidence(nim, peak_ratio);
    elseif strcmp(confidence, 'cl_csd')            % mmf.confidence cl_csd (2026-12-09): both, each read as alone; see confidence_at
        CL  = (L(:, :, :, 1) - L(:, :, :, 2)) ./ L(:, :, :, 1);
        CL2 = csd_peak_confidence(nim, peak_ratio);
    elseif strcmp(confidence, 'cp')                % mmf.confidence cp (2026-12-16): 1 where the planar shape CP = (lambda_2 - lambda_3)/lambda_1 is at most cp_thresh, 0 above it
        CL = double(~((L(:, :, :, 2) - L(:, :, :, 3)) ./ L(:, :, :, 1) > cp_thresh));
    elseif strcmp(confidence, 'map')               % mmf.confidence map (2026-11-27): a given volume, e.g. an oracle crossing map
        CL = map_confidence(confidence_file, dims);
    else                                           % mmf.confidence cl: the tensor alone (also cl_csd without CSD peaks)
        CL = (L(:, :, :, 1) - L(:, :, :, 2)) ./ L(:, :, :, 1);
    end
    nodata = ~(L(:, :, :, 1) > 0) | ~prop | ~(double(nim.FA) >= termination_fa);
    CL(nodata) = NaN;
    if zone_min_cluster > 0
        % mmf.zone_min_cluster (2026-12-16): the zone of the voxels (the larger confidence below
        % hold_min, as below) split into clusters of face neighbours, within each plane with
        % tractography.planar; a cluster of fewer than zone_min_cluster voxels is made trusted
        % (confidence 1 in every confidence read), so isolated zone voxels along single bundles
        % stop the tract from coasting while the solid crossings stay.
        Cv = CL; if strcmp(confidence, 'cl_csd'), CL2(nodata) = NaN; Cv = max(CL, CL2); end
        small = small_zone_clusters(~nodata & Cv < hold_min, zone_min_cluster, normal);
        CL(small) = 1; if strcmp(confidence, 'cl_csd'), CL2(small) = 1; end
        n_cleaned = nnz(small);
        clear Cv small
    end
    Ct = CL; Ct(isnan(CL)) = 0;                                     % interpolated over the tissue only: see confidence_at
    CLI = griddedInterpolant({1:dims(1), 1:dims(2), 1:dims(3)}, Ct, 'linear', 'none');
    TSI = griddedInterpolant({1:dims(1), 1:dims(2), 1:dims(3)}, double(~isnan(CL)), 'linear', 'none');
    if strcmp(confidence, 'cl_csd')
        % The second confidence, the CSD peak count, with interpolants of its own: a point is in the
        % zone only where it is in the zone of cl AND in the zone of csd_peaks, each interpolated and
        % eroded as when it is the only one (confidence_at takes the larger of the two). The voxel
        % confidence below, for the zone of the voxels, is the larger of the two as well (max ignores
        % NaN: in a tissue voxel without a CSD peak CL decides).
        CL2(nodata) = NaN;
        Ct = CL2; Ct(isnan(CL2)) = 0;
        CLI2 = griddedInterpolant({1:dims(1), 1:dims(2), 1:dims(3)}, Ct, 'linear', 'none');
        TSI2 = griddedInterpolant({1:dims(1), 1:dims(2), 1:dims(3)}, double(~isnan(CL2)), 'linear', 'none');
        CL = max(CL, CL2);
        clear CL2
    end
    clear Ct nodata
    if hold_guard > 0
        [a, b, c] = ndgrid([-1 1]);
        probes = hold_guard * [eye(3); -eye(3); [a(:) b(:) c(:)] / sqrt(3)];
    end
    clear L
end
upsample = o('upsample', 1);
if isempty(upsample) || upsample <= 0, upsample = 1; end
v1  = reshape(nim.evec(:, :, :, :, 1), [dims 3]);
zone = false(dims); trusted = false(dims); zone_fraction = 0;
if use_hold
    tissue  = double(nim.FA) >= termination_fa;
    zone    = tissue & CL < hold_min;
    trusted = tissue & CL >= hold_min;
    zone_fraction = nnz(zone) / max(nnz(zone) + nnz(trusted), 1);
    v1      = fill_axis(v1, zone, trusted);
    if zone_fraction > 0.4
        warning('mmf:holdZone', ['nim_tractography_mmf: %.0f%% of the tissue voxels are below mmf.hold_min = %g: at this ' ...
            'floor the zone is the tissue itself rather than its crossings, and tracts will coast much of their length. Lower the floor.'], ...
            100 * zone_fraction, hold_min);
    end
end
Dc  = {v1(:,:,:,1).*v1(:,:,:,1), v1(:,:,:,2).*v1(:,:,:,2), v1(:,:,:,3).*v1(:,:,:,3), ...
       v1(:,:,:,1).*v1(:,:,:,2), v1(:,:,:,1).*v1(:,:,:,3), v1(:,:,:,2).*v1(:,:,:,3)};
for q = 1:6
    Dc{q}(~isfinite(Dc{q})) = 0;     % a non-finite voxel (outside the brain) would poison the whole spline field
end
FAg = double(nim.FA);
gv  = {1:dims(1), 1:dims(2), 1:dims(3)};
if abs(upsample - 1) > 1e-9
    ng   = max(2, round((dims - 1) * upsample) + 1);
    gnew = {linspace(1, dims(1), ng(1)), linspace(1, dims(2), ng(2)), linspace(1, dims(3), ng(3))};
    [GX, GY, GZ] = ndgrid(gnew{1}, gnew{2}, gnew{3});
    for q = 1:6
        gi = griddedInterpolant(gv, Dc{q}, kernel, 'none'); Dc{q} = gi(GX, GY, GZ);
    end
    gi = griddedInterpolant(gv, FAg, kernel, 'none'); FAg = gi(GX, GY, GZ);
    gv = gnew;
    fprintf('MMF: upsample %.4g -> field sampled at %.4g voxel spacing (%d x %d x %d)\n', ...
        upsample, (dims(1)-1)/(ng(1)-1), ng(1), ng(2), ng(3));
end
DI = cell(1, 6);
for q = 1:6, DI{q} = griddedInterpolant(gv, Dc{q}, kernel, 'none'); end
FAI = griddedInterpolant(gv, FAg, 'linear', 'none');      % FA linear: a stop test, not a field (see hinec)
% THE NODAL CONNECTION (mmf.connection: nodal; MMFtractography_notes Sec. 1 and 7). As in the
% suite (diffvectomf -> Computeconnection -> interpGLL), the connection is computed AT THE NODES
% from the nodal frames and interpolated between them, never differentiated at the query point.
% The nodes are the voxel centres and the nodal frame vector is the voxel's v1. Its derivative is
% taken from the dyadic M = v1 v1' (as nim_dyadic_jacobian: dv1/dx_k = (dM/dx_k) v1, exact for
% unit v1; fourth-order central differences of the voxel values, second order in the two outer
% layers), which is free of the arbitrary voxel sign. With 'Twist' 'zero' the step needs the curvature rows w_1j,k = e_j . d e1/dx_k only, and
% the nodal completion e2, e3 of DTI is arbitrary (reference-axis projection, which jumps), so the
% quantity interpolated is the sign- and gauge-free nodal tensor
%     T(a,b,k) = v1_a d(v1_b)/dx_k,
% and at a query point with interpolated axis e1 the derivative is recovered as
%     d e1_b/dx_k = sum_a e1_a T(a,b,k),     w_1j,k = e_j . d e1/dx_k,
% with e_j the query frame. Where the nodal frames are smooth this is the componentwise
% interpolation of w~_1j,k followed by the gauge of Sec. 5; it stays bounded where the axis turns
% fast between voxels, unlike a derivative of the interpolated field.
TI = {};
if strcmp(conn, 'nodal')
    vn = v1; vn(~isfinite(vn)) = 0;
    nrm = sqrt(sum(vn .^ 2, 4)); ok = nrm > 0.5;
    vn = vn ./ max(nrm, eps); vn(repmat(~ok, [1 1 1 3])) = 0;
    J = nodal_jacobian(vn, zone);                                  % [dims 3 3]: dv1_b/dx_k
    TI = cell(3, 3, 3);
    for a = 1:3
        for b = 1:3
            for k = conn_axes                                      % with tractography.planar: not along the normal
                Tq = vn(:, :, :, a) .* J(:, :, :, b, k);
                Tq(~ok | ~isfinite(Tq)) = 0;
                Tq = fill_zone(Tq, zone, trusted);
                if abs(upsample - 1) > 1e-9
                    gi = griddedInterpolant({1:dims(1), 1:dims(2), 1:dims(3)}, Tq, kernel, 'none'); Tq = gi(GX, GY, GZ);
                end
                TI{a, b, k} = griddedInterpolant(gv, Tq, kernel, 'none');
            end
        end
    end
    clear J Tq vn
end
fprintf('MMF: moving frames tractography (advanceFrame), order %d, mode %s%s, %s dyadic field, h = %.3g, MaxTurn %.3g rad/step\n', ...
    order, mode, ifelse(strcmp(mode, 'adaptive'), sprintf(' (tol %.2g rad)', rtol), ''), kernel, h, maxTurn);

% The field, as one value the local functions below receive explicitly (local
% functions, not nested ones: advanceFrame calls the handles from inside its own
% loops, and nested functions would share this workspace).
fld = struct('DI', {DI}, 'FAI', FAI, 'prop', prop, 'dims', dims, 'fa_min', termination_fa, 'delta', delta, ...
             'angle_off', angle_off, 'conn', conn, 'TI', {TI}, 'axes', conn_axes, ...
             'CLI', CLI, 'TSI', TSI, 'CLI2', CLI2, 'TSI2', TSI2, 'probes', probes, 'hold_min', ifelse(use_hold, hold_min, -Inf), ...
             'PK', PK, 'PW', PW, 'follow_tol', follow_tol);
fprintf('MMF: connection %s (%s)\n', conn, ifelse(strcmp(conn, 'nodal'), ...
    'computed at the voxel nodes, interpolated', sprintf('central difference %.2g voxel of the interpolated field', delta)));
if ~isempty(normal)
    fprintf('MMF: planar=%s: the connection has no derivative along voxel axis %d, so a tract keeps that coordinate of its seed, in the data and in a coast\n', plane, normal);
end
names = [reason_names(), {'zone'}];             % why a seed is skipped: e1_at's codes, then a seed in the zone (mmf.seed_trusted)
hold_args = {};
if use_hold
    hold_args = {'Confidence', @(X) confidence_at(X, fld), 'HoldMin', hold_min, 'HoldK', hold_k, 'HoldCurvature', hold_mode, ...
                 'CoastMax', round(coast_max / h), 'SeedGrace', seed_grace, 'SeedFollow', seed_follow, 'AgreeTol', agree_tol};   % 'ExitTol', exit_tol, 'ExitDelay', round(exit_delay / h): obsolete 2026-11-23
    if use_follow
        hold_args = [hold_args, {'Guide', @(X, V) peak_guide_at(X, V, fld), 'GuideTol', follow_tol}];
    end
    if seed_highest                                 % MMF-4s from every seed: the largest peak, only for the tracts following from their seed in the zone
        hold_args = [hold_args, {'Guide', @(X, V) highest_peak_guide_at(X, V, fld), 'GuideTol', follow_tol, 'GuideFollowOnly', true, 'SeedFillBuffer', seed_fill}];
    end
    if coast_pull > 0                               % 2026-12-14: a coasting node turns its heading part of the way toward the CSD peak nearest it, within follow_tol
        hold_args = [hold_args, {'Pull', @(X, V) peak_guide_at(X, V, fld), 'PullTol', follow_tol, 'PullWeight', 1 - (1 - coast_pull) ^ h}];
        fprintf('MMF: coast_pull %.3g per voxel of arc (%.3g per step): a node that coasts on its buffer turns its heading that far toward the CSD peak nearest it, where one lies within %.3g rad; the buffer''s curvature is kept\n', coast_pull, 1 - (1 - coast_pull) ^ h, follow_tol);
    end
    fprintf('MMF: %s through degenerate data, %s below %.3g (%.1f%% of the tissue voxels) eroded by %.3g voxel, from %d trusted nodes, %s, %s\n', ...
        ifelse(strcmp(hold_mode, 'hold'), 'MMF-4h holds the connection', 'MMF-4s marches the connection'), ...
        ifelse(strcmp(confidence, 'csd_peaks'), sprintf('confidence csd_peaks (1 for one CSD peak, peak_ratio %g)', peak_ratio), ifelse(strcmp(confidence, 'cl_csd'), sprintf('confidence cl_csd (the zone is the overlap of the zones of CL and of the CSD peaks, peak_ratio %g)', peak_ratio), ifelse(strcmp(confidence, 'cp'), sprintf('confidence cp (0 where the planar shape CP = (l2 - l3)/l1 of the tensor is above cp_thresh %g, 1 elsewhere)', cp_thresh), ifelse(strcmp(confidence, 'map'), sprintf('confidence map %s', confidence_file), ifelse(strcmp(confidence_asked, 'cl_csd'), 'CL (mmf.confidence cl_csd without CSD peaks: the zone of CL alone)', 'CL'))))), hold_min, 100 * zone_fraction, hold_guard, hold_k, ...
        ifelse(isfinite(coast_max), sprintf('at most %.3g voxels of arc', coast_max), 'no cap of the coast'), ...
        ifelse(seed_grace > 0, sprintf('no exit test, the data read for %.3g voxel from every seed (seed_grace)', seed_grace), 'no exit test'));
    if seed_highest
        fprintf('MMF-4s (seed_highest_peak): every seed is tracked; a seed in the zone starts on the largest CSD peak of its voxel and follows the largest CSD peak within %.3g rad of its heading until its first trusted node (reading the data where none lies within), then the scheme as usual; a tract entering the zone again coasts on its buffer\n', follow_tol);
        if seed_fill, fprintf('MMF-4s seed_fill_buffer: the follow from a zone seed ends once the buffer holds %d connections; the tract then coasts on it until trusted data\n', hold_k); end
    elseif seed_peak
        fprintf('MMF: seed_peak: a seed in the zone starts on the largest CSD peak of its voxel and follows the CSD peak nearest its heading until its first trusted node, reading the data where no peak lies within follow_tol\n');
    end
    if seed_follow
        fprintf('MMF: seed_follow: every seed is tracked; a tract seeded in the zone reads the data like MMF-4a until its first node with confidence at least %.3g, and the scheme applies from there\n', hold_min);
    end
    if isfinite(agree_tol)
        fprintf('MMF: agree_tol %.3g rad (%.1f deg): after a coast the tract is re-anchored only where the data''s axis is within that angle of its heading, and coasts on elsewhere\n', ...
            agree_tol, rad2deg(agree_tol));
    end
    if use_follow
        fprintf('MMF: %sfollow csd_peaks: in the zone a tract follows the CSD peak nearest its heading where one lies within %.3g rad (%.1f deg) of it, and coasts elsewhere; %d of the %d voxels of the zone have a peak that counts\n', ...
            ifelse(strcmp(hold_mode, 'march') && strcmp(confidence, 'csd_peaks'), 'MMF-4c = MMF-4s with confidence csd_peaks and ', ''), follow_tol, rad2deg(min(follow_tol, pi / 2)), nnz(zone(:) & any(isfinite(PK(:, :, 1)), 2)), nnz(zone));
    end
        % ifelse(isfinite(exit_tol), sprintf('exit test %.3g rad', exit_tol), 'no exit test'));   % obsolete 2026-11-23
end

% ---- seeds -------------------------------------------------------------------
seed_points = seeds_from_mask(options.seed_mask, options, dims);
n_seeds = size(seed_points, 1);
[e1s, alive_seed, code0] = e1_at(seed_points, fld);
n_direction = nnz(alive_seed);
seed_conf = NaN(n_seeds, 1);                    % the confidence of a seed skipped in the zone, for its trace
if use_hold && seed_trusted
    % A seed in the zone has no trusted node and would coast straight along the filled axis.
    % The test is advanceFrame's own at a first node: the confidence finite and below the floor.
    ia = find(alive_seed);
    cs = confidence_at(seed_points(ia, :), fld);
    iz = ia(isfinite(cs) & cs < hold_min);
    seed_conf(iz) = cs(isfinite(cs) & cs < hold_min);
    code0(iz) = numel(names); alive_seed(iz) = false;
end
skipped_cnt = arrayfun(@(c) nnz(code0 == c), 1:numel(names))';   % the seeds not tracked, by reason
has = find(skipped_cnt > 0);
if use_hold && seed_trusted
    fprintf('MMF: %d seeds, %d inside tissue with a direction, of which %d in the zone (confidence below %.3g) are not tracked (mmf.seed_trusted)\n', ...
        n_seeds, n_direction, skipped_cnt(end), hold_min);
else
    fprintf('MMF: %d seeds, %d inside tissue with a direction\n', n_seeds, n_direction);
end

% ---- which seeds are traced per step (debug.trace) ---------------------------
do_trace = false(n_seeds, 1);
if o('trace', false)
    tmax = o('trace_max', 200);
    if tmax <= 0 || tmax >= n_seeds, do_trace(:) = true; else, do_trace(round(linspace(1, n_seeds, tmax))) = true; end
    fprintf('MMF: per-step tracing enabled for %d of %d seeds\n', nnz(do_trace), n_seeds);
end
dirnames = {'forward', 'backward'};
H0 = NaN(n_seeds, 3);                           % mmf.seed_peak (scheme 1 of MMF-4c): the largest CSD peak at a seed in the zone
if seed_peak
    ia = find(alive_seed);
    cs = confidence_at(seed_points(ia, :), fld);
    iz = ia(isfinite(cs) & cs < hold_min);
    vz = min(max(round(seed_points(iz, :)), 1), dims);
    li = sub2ind(dims, vz(:, 1), vz(:, 2), vz(:, 3));
    W  = reshape(double(nim.peak_w), [], size(PK, 2));
    Wz = W(li, :);  Wz(~isfinite(PK(li, :, 1))) = -Inf;
    [wmax, jp] = max(Wz, [], 2);
    ok = isfinite(wmax);
    pz = NaN(numel(iz), 3);
    for q = reshape(find(ok), 1, [])
        pz(q, :) = reshape(PK(li(q), jp(q), :), 1, 3);
    end
    sg = sign(sum(pz .* e1s(iz, :), 2));  sg(sg == 0 | ~isfinite(sg)) = 1;
    H0(iz, :) = sg .* pz;
    fprintf('MMF: seed_peak: %d seeds in the zone, %d start on their largest CSD peak\n', numel(iz), nnz(ok));
end

% ---- march all live seeds together, in chunks, both directions -----------------
dom   = struct('xlim', [1 dims(1)], 'ylim', [1 dims(2)], 'zlim', [1 dims(3)]);
wFcn  = @(X) connection_at(X, fld);
mfFcn = @(X) frames_at(X, fld);
live  = find(alive_seed);
half  = cell(n_seeds, 2);                       % forward, backward halves (seed first)
term  = cell(n_seeds, 2);                       % termination reason per half
trace_fwd = cell(n_seeds, 1); trace_bwd = cell(n_seeds, 1);
n_re = 0; n_st = 0; n_co = 0; n_on = 0;         % re-anchored steps / steps / coasted steps / steps coasted on at a trusted node (mmf.agree_tol)
n_gu = 0;                                       % steps that end at a node of the zone where the tract follows a CSD peak (mmf.follow)
n_pu = 0;                                       % steps that end at a coasting node pulled toward a CSD peak (mmf.coast_pull, 2026-12-14)
chunk = 4000;
progress = nim_tracking_progress('MMF', numel(live));
t0 = tic;
% mmf.seed_borrow (scheme 3, 2026-12-08, a trial): two passes. The seeds in trusted data first; the
% nodes of their tracts (position, heading e_1 and the curvature vector the tract used there) are
% kept, up to BK per voxel at random; then each seed in the zone takes the heading and curvature of the
% nearest such node in its voxel (its buffer starts with that one connection) and is tracked by the
% scheme as a tract inside the zone. A seed in the zone without such a node follows the data
% (seed_follow; with follow csd_peaks it starts on its largest peak, seed_peak).
passes = {live};
BH = NaN(n_seeds, 3); BKv = NaN(n_seeds, 3);
if seed_borrow
    csl = confidence_at(seed_points(live, :), fld);
    zl  = isfinite(csl) & csl < hold_min;
    passes = {live(~zl), live(zl)};
    BKN = 8; bvox = []; bpos = zeros(0, 3); bhd = zeros(0, 3); bkv = zeros(0, 3); bpri = zeros(0, 1);
    zvox = false(dims); vz = min(max(round(seed_points(live(zl), :)), 1), dims);
    zvox(sub2ind(dims, vz(:, 1), vz(:, 2), vz(:, 3))) = true;   % the voxels that hold a seed in the zone
    brng = RandStream('mt19937ar', 'Seed', 1);
    fprintf('MMF: seed_borrow: pass 1 tracks the %d seeds in trusted data, pass 2 the %d seeds in the zone\n', nnz(~zl), nnz(zl));
end
for ip = 1:numel(passes)
livep = passes{ip};
if ip == 2                                      % mmf.seed_borrow: the heading and curvature of the nearest node of a pass-1 tract
    nb = 0;
    if ~isempty(bvox)
        [ub, ~, ib] = unique(bvox);
        first = accumarray(ib, (1:numel(ib))', [], @min);
        cnt   = accumarray(ib, 1);
        for q = 1:numel(livep)
            k = livep(q); x = seed_points(k, :);
            vk = min(max(round(x), 1), dims); lk = sub2ind(dims, vk(1), vk(2), vk(3));
            j = find(ub == lk, 1);
            if isempty(j), continue; end
            rows = first(j):(first(j) + cnt(j) - 1);
            [~, m1] = min(sum((bpos(rows, :) - x) .^ 2, 2));
            r1 = rows(m1);
            hv = bhd(r1, :); sg1 = sign(hv * e1s(k, :)'); if sg1 == 0, sg1 = 1; end
            BH(k, :) = sg1 * hv;  BKv(k, :) = bkv(r1, :);  nb = nb + 1;
        end
    end
    fprintf('MMF: seed_borrow: %d of the %d seeds in the zone borrow the start of a pass-1 tract; the others follow the data\n', nb, numel(livep));
end
for c0 = 1:chunk:numel(livep)
    idx = livep(c0:min(c0 + chunk - 1, numel(livep)));
    S   = seed_points(idx, :);
    d0  = e1s(idx, :);
    sp_args = {};
    for dirn = 1:2
        sgn = 3 - 2 * dirn;                     % +1 forward, -1 backward
        sp_args = {};
        if seed_peak, sp_args = {'SeedHeading', sgn * H0(idx, :)}; end
        if seed_borrow && ip == 2, sp_args = [sp_args, {'SeedBorrow', struct('H', sgn * BH(idx, :), 'K', BKv(idx, :))}]; end
        [tr, fr, info] = advanceFrame(wFcn, mfFcn, dom, S, sgn * d0, h, smax, ...
            'Order', order, 'Mode', mode, 'ReanchorTol', rtol, 'Twist', 'zero', 'MaxTurn', maxTurn, hold_args{:}, sp_args{:});
        % Drop a clipped boundary point, and a last node that lies outside tissue
        % (since 2026-11-16 the earlier nodes of a straight run through non-tissue stay).
        Pq = tr(:);
        for q = 1:numel(idx)
            if info.clipped(q), Pq{q} = Pq{q}(1:end-1, :); end
        end
        ends = cell2mat(cellfun(@(P) P(end, :), Pq, 'UniformOutput', false));
        [~, okend] = e1_at(ends, fld);
        for q = 1:numel(idx)
            k = idx(q);
            P = Pq{q}; xdrop = zeros(0, 3);
            if ~okend(q) && size(P, 1) > 1, xdrop = P(end, :); P = P(1:end-1, :); end
            jm = [];
            if mask_stop                        % mmf.mask_stop (2026-11-27): the half ends at its last node inside the mask
                vm = round(P); inv = all(vm >= 1, 2) & all(vm <= dims, 2);
                inm = false(size(P, 1), 1); inm(inv) = prop(sub2ind(dims, vm(inv, 1), vm(inv, 2), vm(inv, 3)));
                jm = find(~inm(2:end), 1);
                if ~isempty(jm), P = P(1:jm, :); end
            end
            jf = [];
            if fa_stop && size(P, 1) > 1        % mmf.fa_stop (2026-12-01): the half ends at its last node before the FA floor
                faP = FAI(P(:, 1), P(:, 2), P(:, 3));
                jf = find(~(faP(2:end) >= termination_fa), 1);   % below the floor or not finite; the seed is node 1
                if ~isempty(jf) && fa_ext > 0           % mmf.fa_ext (2026-12-26): keep up to fa_ext voxels of arc past node jf
                    arc = [0; cumsum(sqrt(sum(diff(P(jf:end, :)) .^ 2, 2)))];   % arc from node jf
                    okx = arc <= fa_ext + 1e-9 & (faP(jf:end) >= fa_ext_min);
                    je  = find(~okx(2:end), 1);          % the first node past jf that ends the extension
                    if isempty(je), je = numel(okx); end
                    if je > 1, n_ext = n_ext + 1; n_ext_nodes = n_ext_nodes + je - 1; jf = jf + je - 1; end
                    if jf >= size(P, 1), jf = []; end    % the whole half is within the extension
                end
                if ~isempty(jf), P = P(1:jf, :); end
            end
            half{k, dirn} = P;
            if seed_borrow && ip == 1 && size(P, 1) > 1  % mmf.seed_borrow: the nodes of a pass-1 tract in voxels that hold a seed in the zone
                nn = min(size(P, 1), size(info.held{q}, 1));
                vP = min(max(round(P(1:nn, :)), 1), dims); lP = sub2ind(dims, vP(:, 1), vP(:, 2), vP(:, 3));
                use = find(zvox(lP));
                if ~isempty(use)
                    Fq = fr{q}(use, :, :); Oq = info.held{q}(use, :, :); mq = size(Fq, 2);
                    kv = zeros(numel(use), 3);
                    for jj = 2:mq
                        kv = kv + Oq(:, 1, jj) .* reshape(Fq(:, jj, 1:3), numel(use), 3);
                    end
                    ok = all(isfinite(kv), 2);
                    use = use(ok);
                    bvox = [bvox; lP(use)]; bpos = [bpos; P(use, :)];                      %#ok<AGROW>
                    bhd  = [bhd; reshape(Fq(ok, 1, 1:3), nnz(ok), 3)]; bkv = [bkv; kv(ok, :)];   %#ok<AGROW>
                    bpri = [bpri; rand(brng, nnz(ok), 1)];                                 %#ok<AGROW>
                end
            end
            if ~isempty(jf), term{k, dirn} = 'fa';               % the cut of P above is the earlier of the two
            elseif ~isempty(jm), term{k, dirn} = 'outside_mask';
            else, term{k, dirn} = why_stopped(info.stop{q}, P, fr{q}, h, fld, xdrop); end
            re = info.reanchored{q}(2:size(P, 1));
            n_re = n_re + nnz(re); n_st = n_st + numel(re);
            n_co = n_co + nnz(info.coasted{q}(2:size(P, 1)));
            if use_hold && isfinite(agree_tol)   % coasted with a trusted confidence: the data disagreed with the heading
                n_on = n_on + nnz(info.coasted{q}(2:size(P, 1)) & info.confidence{q}(2:size(P, 1)) >= hold_min);
            end
            if use_follow || seed_highest, n_gu = n_gu + nnz(info.guided{q}(2:size(P, 1))); end
            if coast_pull > 0, n_pu = n_pu + nnz(info.pulled{q}(2:size(P, 1))); end
            if do_trace(k)
                rec = trace_record(P, fr{q}, info, q, h, term{k, dirn}, dirnames{dirn}, fld);
                if dirn == 1, trace_fwd{k} = rec; else, trace_bwd{k} = rec; end
            end
        end
    end
    progress(numel(idx), false);
    if seed_borrow && ip == 1 && ~isempty(bvox)  % keep BKN nodes per voxel, at random
        [~, ord] = sortrows([bvox, -bpri]);
        bvox = bvox(ord); bpos = bpos(ord, :); bhd = bhd(ord, :); bkv = bkv(ord, :); bpri = bpri(ord);
        st = [true; diff(bvox) ~= 0]; grp = cumsum(st);
        pos = (1:numel(bvox))'; fs = find(st); pos = pos - fs(grp) + 1;
        keep = pos <= BKN;
        bvox = bvox(keep); bpos = bpos(keep, :); bhd = bhd(keep, :); bkv = bkv(keep, :); bpri = bpri(keep);
    end
end
end
progress(numel(live), true);
fprintf('MMF: tracking %.1f s\n', toc(t0));
if fa_ext > 0, fprintf('MMF: fa_ext %g voxels (FA >= %g): %d half-tracks reach past the FA floor, %d nodes\n', fa_ext, fa_ext_min, n_ext, n_ext_nodes); end

% ---- combine the halves, apply the length rule ---------------------------------
tracks = cell(n_seeds, 1);
kept   = false(n_seeds, 1);
for k = live(:)'
    fwd = half{k, 1}; bwd = half{k, 2};
    if size(fwd, 1) > 1, fwd = fwd(2:end, :); else, fwd = zeros(0, 3); end
    if size(bwd, 1) > 1, bwd = flipud(bwd(2:end, :)); else, bwd = zeros(0, 3); end
    track = [bwd; seed_points(k, :); fwd];
    if size(track, 1) >= 2 && sum(sqrt(sum(diff(track, 1, 1).^2, 2))) >= min_length
        tracks{k} = track; kept(k) = true;
    end
end
tracks = reshape(tracks(kept), [], 1);

meta = struct();
meta.seed_index  = reshape(find(kept), 1, []);
meta.seed_points = seed_points(kept, :);
meta.n_seeds     = n_seeds;
% meta.mmf.exit_tol and exit_delay: left out since 2026-11-23 (mmf.exit_tol and mmf.exit_delay obsolete)
meta.mmf = struct('order', order, 'mode', mode, 'reanchor_tol', rtol, 'twist', 'zero', 'planar', plane, ...
                  'max_turn_rad', ifelse(angle_off, Inf, maxTurn), 'gradient_delta', delta, 'connection', conn, 'kernel', kernel, ...
                  'hold', hold_mode, 'hold_min', hold_min, 'hold_k', hold_k, 'hold_guard', hold_guard, 'zone_fraction', zone_fraction, 'zone_min_cluster', zone_min_cluster, 'zone_cleaned_voxels', n_cleaned, ...
                  'coast_max', coast_max, 'agree_tol', ifelse(use_hold, agree_tol, Inf), 'coasted_on_fraction', n_on / max(n_st, 1), 'follow', ifelse(use_hold, follow, 'none'), 'follow_tol', follow_tol, 'guided_fraction', n_gu / max(n_st, 1), 'seed_trusted', seed_trusted, 'seed_follow', use_hold && seed_follow, 'seed_peak', seed_peak, 'seed_borrow', seed_borrow, 'seed_highest_peak', seed_highest, 'seed_fill_buffer', seed_fill, 'coast_pull', coast_pull, 'pulled_fraction', n_pu / max(n_st, 1), 'seed_grace', ifelse(use_hold, seed_grace, 0), 'mask_stop', mask_stop, 'fa_stop', fa_stop, 'fa_ext', fa_ext, 'fa_ext_min', fa_ext_min, 'fa_ext_halves', n_ext, 'fa_ext_nodes', n_ext_nodes, 'confidence', ifelse(use_hold, confidence, 'none'), 'confidence_asked', ifelse(use_hold, confidence_asked, 'none'), 'peak_ratio', peak_ratio, 'cp_thresh', cp_thresh, 'confidence_file', ifelse(use_hold && strcmp(confidence, 'map'), confidence_file, ''), ...
                  'reanchored_fraction', n_re / max(n_st, 1), 'coasted_fraction', n_co / max(n_st, 1), 'seeds_alive', nnz(alive_seed), ...
                  'seeds_skipped', struct('reason', {reshape(names(has), [], 1)}, 'count', {skipped_cnt(has)}));
tt = term(alive_seed, :); tt = tt(:); tt = tt(~cellfun(@isempty, tt));
if ~isempty(tt)
    [u, ~, ii] = unique(tt); cnt = accumarray(ii, 1); [cnt, ord] = sort(cnt, 'descend');
    meta.termination = struct('reason', {u(ord)}, 'count', {cnt});
    fprintf('MMF termination (%d half-tracks):', numel(tt));
    for j = 1:numel(cnt), fprintf(' %s=%.1f%%', u{ord(j)}, 100 * cnt(j) / numel(tt)); end
    fprintf('\n');
else
    meta.termination = struct('reason', {cell(0, 1)}, 'count', {zeros(0, 1)});
end
if any(do_trace)
    ti = find(do_trace(:))';
    for k = ti(~alive_seed(ti))                 % a skipped seed: a zero-step record with its reason
        trace_fwd{k} = trace_skipped(seed_points(k, :), names{code0(k)}, dirnames{1}, fld, seed_conf(k));
        trace_bwd{k} = trace_skipped(seed_points(k, :), names{code0(k)}, dirnames{2}, fld, seed_conf(k));
    end
    meta.trace = struct('seed_index', num2cell(ti), ...
                        'seed_point', num2cell(seed_points(ti, :), 2)', ...
                        'forward',    trace_fwd(ti)', ...
                        'backward',   trace_bwd(ti)');
end
fprintf('MMF: %d of %d seeds gave a track >= %.3g voxels; %.1f%% of the steps re-anchored, %.1f%% coasted%s\n', ...
    numel(tracks), n_seeds, min_length, 100 * meta.mmf.reanchored_fraction, 100 * meta.mmf.coasted_fraction, ...
    [ifelse(use_hold && isfinite(agree_tol), sprintf(' (%.1f%% of the steps coasted on in trusted data, agree_tol)', 100 * meta.mmf.coasted_on_fraction), ''), ...
     ifelse(use_follow, sprintf(' (%.1f%% of the steps followed a CSD peak in the zone, follow)', 100 * meta.mmf.guided_fraction), ''), ...
     ifelse(seed_highest, sprintf(' (%.1f%% of the steps followed the largest CSD peak from a seed in the zone)', 100 * meta.mmf.guided_fraction), ''), ...
     ifelse(coast_pull > 0, sprintf(' (%.1f%% of the steps coasted pulled toward a CSD peak, coast_pull)', 100 * meta.mmf.pulled_fraction), '')]);

end

% =============================================================================
% The data's frame field and connection, vectorized over query points. Local
% functions with the field passed in explicitly (see the note at fld above).
% =============================================================================
function names = reason_names()
% The failure codes of e1_at, in the order they are tested.
names = {'outside', 'outside_mask', 'outside_domain', 'fa', 'no_direction'};
end

function [e1, ok, code] = e1_at(X, fld)
% Principal axis of the interpolated dyadic at the rows of X. code is 0 where
% the point is usable and otherwise the first failing test: 1 outside the
% volume, 2 outside the propagation mask, 3 FA not finite (outside the
% interpolation domain), 4 below the FA floor, 5 no well-conditioned
% principal axis (reason_names); ok = code == 0.
n  = size(X, 1);
e1 = NaN(n, 3); code = ones(n, 1);
inside = all(X >= 1, 2) & all(X <= fld.dims, 2);
if any(inside)
    xi  = X(inside, :);
    vox = min(max(round(xi), 1), fld.dims);
    inm = fld.prop(sub2ind(fld.dims, vox(:, 1), vox(:, 2), vox(:, 3)));
    fa  = fld.FAI(xi(:, 1), xi(:, 2), xi(:, 3));
    c   = zeros(nnz(inside), 6);
    for q = 1:6, c(:, q) = fld.DI{q}(xi(:, 1), xi(:, 2), xi(:, 3)); end
    v = principal_axis(c(:, 1), c(:, 2), c(:, 3), c(:, 4), c(:, 5), c(:, 6));
    ci = zeros(nnz(inside), 1);
    ci(~inm) = 2;
    ci(ci == 0 & ~isfinite(fa)) = 3;
    ci(ci == 0 & fa < fld.fa_min) = 4;
    ci(ci == 0 & any(~isfinite(v), 2)) = 5;
    v(ci ~= 0, :) = NaN;
    e1(inside, :) = v;
    code(inside)  = ci;
end
ok = code == 0;
end

function E = frames_at(X, fld)
% Data frames [n x 3 x 3]: e1 the principal axis, e2 by reference-axis
% projection (the Cartesian axis least aligned with e1), e3 = e1 x e2.
n  = size(X, 1);
e1 = e1_at(X, fld);
[~, ax] = min(abs(e1), [], 2);
r  = zeros(n, 3); r(sub2ind([n 3], (1:n)', ax)) = 1;
e2 = r - sum(r .* e1, 2) .* e1;
e2 = e2 ./ sqrt(sum(e2 .^ 2, 2));
e3 = cross(e1, e2, 2);
E = zeros(n, 3, 3);
E(:, 1, :) = reshape(e1, n, 1, 3);
E(:, 2, :) = reshape(e2, n, 1, 3);
E(:, 3, :) = reshape(e3, n, 1, 3);
end

function w = connection_at(X, fld)
% Connection components w(n,i,j,k) = e_j . d e_i/dx_k of the data frames:
% the curvature rows (i = 1) from central differences of the interpolated
% principal axis (one-sided at a face of the volume), sign aligned; the
% twist row w_23 is set to zero (the scheme runs with 'Twist' 'zero').
% Non-finite where the point is invalid.
if strcmp(fld.conn, 'nodal'), w = connection_nodal(X, fld); return; end
n  = size(X, 1);
E  = frames_at(X, fld);
e1 = reshape(E(:, 1, :), n, 3); e2 = reshape(E(:, 2, :), n, 3); e3 = reshape(E(:, 3, :), n, 3);
w  = zeros(n, 3, 3, 3);
for k = fld.axes                                      % with tractography.planar: no derivative along the normal
    Xp = X; Xm = X;                                   % the stencil, one-sided at the faces of the volume
    Xp(:, k) = min(X(:, k) + fld.delta, fld.dims(k));
    Xm(:, k) = max(X(:, k) - fld.delta, 1);
    ep = e1_at(Xp, fld); em = e1_at(Xm, fld);
    ep = ep .* sign(sum(ep .* e1, 2) + 1e-300);       % align the signs of the line field
    em = em .* sign(sum(em .* e1, 2) + 1e-300);
    span = Xp(:, k) - Xm(:, k);
    de1  = (ep - em) ./ span;
    de1(span == 0, :) = 0;                            % a volume one voxel thick along k: no variation
    w12 = sum(e2 .* de1, 2);
    w13 = sum(e3 .* de1, 2);
    w(:, 1, 2, k) =  w12;  w(:, 2, 1, k) = -w12;
    w(:, 1, 3, k) =  w13;  w(:, 3, 1, k) = -w13;
end
bad = any(~isfinite(reshape(w, n, [])), 2) | any(~isfinite(e1), 2);
w(bad, :, :, :) = NaN;
end

function J = nodal_jacobian(e, zone)
% J(:,:,:,b,k) = d e_b / d x_k at the voxel nodes from the dyadic M = e e' (sign-free):
% (dM/dx_k) e = de/dx_k for unit e. Fourth-order central differences of M along each axis,
% second order in the two outer layers (MATLAB gradient there); a voxel outside the zone of
% mmf.hold never reads one inside it, see zone_free_difference.
dims = size(e); dims = dims(1:3);
J = zeros([dims 3 3]);
for a = 1:3
    for b = a:3
        Mab = e(:, :, :, a) .* e(:, :, :, b);
        [g2, g1, g3] = gradient(Mab); g = {g1, g2, g3};
        for k = 1:3
            if dims(k) >= 5
                % circshift(M, s, k) at index i holds M(i - s): (M(i-2) - 8M(i-1) + 8M(i+1) - M(i+2))/12
                d4 = (circshift(Mab, 2, k) - 8 * circshift(Mab, 1, k) + 8 * circshift(Mab, -1, k) ...
                      - circshift(Mab, -2, k)) / 12;
                idx = repmat({':'}, 1, 3); idx{k} = 3:dims(k) - 2;
                g{k}(idx{:}) = d4(idx{:});
            end
            if any(zone(:))
                g{k} = zone_free_difference(g{k}, Mab, ~zone, k);
            end
            J(:, :, :, a, k) = J(:, :, :, a, k) + g{k} .* e(:, :, :, b);
            if b ~= a, J(:, :, :, b, k) = J(:, :, :, b, k) + g{k} .* e(:, :, :, a); end
        end
    end
end
end

function g = zone_free_difference(g, M, ok, k)
% g, the derivative of M along k, at the voxels of ok whose stencil reaches outside ok (the
% zone): from the voxels of ok alone, central or one-sided, of second order where there are
% enough of them, zero where a voxel has no neighbour in ok along k.
okp = shifted(ok, 1, k);  okq = shifted(ok, 2, k);  okm = shifted(ok, -1, k);  okn = shifted(ok, -2, k);
Mp  = shifted(M, 1, k);   Mq  = shifted(M, 2, k);   Mm  = shifted(M, -1, k);   Mn  = shifted(M, -2, k);
near = ~shifted(~ok, 1, k) & ~shifted(~ok, 2, k) & ~shifted(~ok, -1, k) & ~shifted(~ok, -2, k);
cut = ok & ~near;
c2  = cut & okp & okm;
f2  = cut & okp & okq & ~okm;
b2  = cut & okm & okn & ~okp;
f1  = cut & okp & ~okq & ~okm;
b1  = cut & okm & ~okn & ~okp;
g(cut) = 0;
g(c2) = (Mp(c2) - Mm(c2)) / 2;
g(f2) = (-3 * M(f2) + 4 * Mp(f2) - Mq(f2)) / 2;
g(b2) = (3 * M(b2) - 4 * Mm(b2) + Mn(b2)) / 2;
g(f1) = Mp(f1) - M(f1);
g(b1) = M(b1) - Mm(b1);
end

function B = shifted(A, n, k)
% A at the index i + n along k, zero (false) beyond the volume.
B = circshift(A, -n, k);
idx = repmat({':'}, 1, 3);
if n > 0, idx{k} = size(A, k) - n + 1:size(A, k); else, idx{k} = 1:-n; end
B(idx{:}) = 0;
end

function w = connection_nodal(X, fld)
% Connection of the query frames from the interpolated nodal tensor T (see THE NODAL CONNECTION).
n  = size(X, 1);
E  = frames_at(X, fld);
e1 = reshape(E(:, 1, :), n, 3); e2 = reshape(E(:, 2, :), n, 3); e3 = reshape(E(:, 3, :), n, 3);
w  = zeros(n, 3, 3, 3);
ok = all(isfinite(e1), 2);
xi = X(ok, :);
for k = fld.axes                                      % with tractography.planar: no derivative along the normal
    de1 = zeros(nnz(ok), 3);                          % d e1 / dx_k at the query points
    for b = 1:3
        for a = 1:3
            de1(:, b) = de1(:, b) + e1(ok, a) .* fld.TI{a, b, k}(xi(:, 1), xi(:, 2), xi(:, 3));
        end
    end
    w12 = NaN(n, 1); w13 = NaN(n, 1);
    w12(ok) = sum(e2(ok, :) .* de1, 2);
    w13(ok) = sum(e3(ok, :) .* de1, 2);
    w(:, 1, 2, k) =  w12;  w(:, 2, 1, k) = -w12;
    w(:, 1, 3, k) =  w13;  w(:, 3, 1, k) = -w13;
end
bad = any(~isfinite(reshape(w, n, [])), 2) | ~ok;
w(bad, :, :, :) = NaN;
end

function F = fill_zone(F, zone, known)
% The field F in the voxels of the zone from the trusted voxels around them, layer by
% layer from the outside in, each voxel the mean of its 3 x 3 x 3 neighbours known so far.
if ~any(zone(:)), return; end
box = ones(3, 3, 3);
for it = 1:max(size(zone))
    nk    = convn(double(known), box, 'same');
    front = zone & ~known & nk > 0;
    if ~any(front(:)), break; end
    Fk    = convn(F .* known, box, 'same');
    F(front) = Fk(front) ./ nk(front);
    known = known | front;
end
end

function v1 = fill_axis(v1, zone, known)
% The principal axis in the voxels of the zone, from the dyadic filled by fill_zone.
ab = [1 1; 2 2; 3 3; 1 2; 1 3; 2 3];
v1(~isfinite(v1)) = 0;
M = cell(1, 6);
for q = 1:6
    Mq   = fill_zone(v1(:, :, :, ab(q, 1)) .* v1(:, :, :, ab(q, 2)), zone, known);
    M{q} = Mq(zone);
end
v = principal_axis(M{:});
v(~isfinite(v)) = 0;
for a = 1:3
    va = v1(:, :, :, a);
    va(zone) = v(:, a);
    v1(:, :, :, a) = va;
end
end

function c = confidence_at(X, fld)
% The confidence of the data at the rows of X for the hold scheme: CL interpolated
% over the voxels of tissue alone (the weights renormalized in the cell), eroded
% (min ignores NaN, so the erosion stays within the data), so that the edge of the
% tissue is not a zone. NaN where the point is not tissue, as e1_at tests it short
% of the principal axis: advanceFrame then reads the connection, which is not
% finite there (since 2026-11-16 taken as zero: the tract crosses it straight),
% whereas 'no_direction', the degenerate data themselves, is left to the zone.
c = NaN(size(X, 1), 1);
inside = all(X >= 1, 2) & all(X <= fld.dims, 2);
if ~any(inside), return; end
xi  = X(inside, :);
vox = min(max(round(xi), 1), fld.dims);
fa  = fld.FAI(xi(:, 1), xi(:, 2), xi(:, 3));
ok  = fld.prop(sub2ind(fld.dims, vox(:, 1), vox(:, 2), vox(:, 3))) & fa >= fld.fa_min;
ci  = eroded_confidence(xi, fld.CLI, fld.TSI, fld.probes);
if ~isempty(fld.CLI2)
    % mmf.confidence cl_csd (2026-12-09): the larger of the two confidences, so that the point is below
    % the floor only where both are, that is in the zone of cl and in the zone of csd_peaks. max ignores
    % NaN: where the CSD has no data (no tissue voxel with a peak around the point) CL decides.
    ci = max(ci, eroded_confidence(xi, fld.CLI2, fld.TSI2, fld.probes));
end
ci(~ok) = NaN;
c(inside) = ci;
end

function ci = eroded_confidence(xi, CLI, TSI, probes)
% A voxel confidence at the rows of xi: interpolated over the voxels that have one (CLI the values with
% zero elsewhere, TSI 1 where there is one), and the smallest of the point and the probes around it.
ci = CLI(xi(:, 1), xi(:, 2), xi(:, 3)) ./ TSI(xi(:, 1), xi(:, 2), xi(:, 3));
for q = 1:size(probes, 1)
    pq = xi + probes(q, :);
    ci = min(ci, CLI(pq(:, 1), pq(:, 2), pq(:, 3)) ./ TSI(pq(:, 1), pq(:, 2), pq(:, 3)));
end
end

function reason = why_stopped(stop, P, F, hh, fld, xdrop)
% advanceFrame's reasons, with 'nan' resolved into what made the connection
% non-finite (an advanceFrame with line 945 on; since 2026-11-16 'nan' no longer
% occurs and fa, outside_mask and outside_domain are no stop reasons any more):
% the node dropped for lying outside tissue (xdrop, if any), else
% the first failing point among the stages of the next step (its midpoint and
% end along the carried e1, then the node itself), each with the six probes
% of the central-difference stencil, in the order the tests are applied. A
% point of the zone without a direction is no reason: the coast never read it.
switch stop
    case 'boundary', reason = 'outside';
    case 'length',   reason = 'max_arc';
    case {'coast', 'exit', 'focus'}, reason = stop;
    case 'turn'
        if fld.angle_off, reason = 'no_direction'; else, reason = 'angle'; end   % see the ceiling at maxTurn
    otherwise
        if isempty(P), reason = 'outside'; return; end
        p   = P(end, :); e = reshape(F(size(P, 1), 1, :), 1, 3);
        pts = [xdrop; p + 0.5 * hh * e; p + hh * e; p];
        d   = fld.delta;
        st  = [0 0 0; d 0 0; -d 0 0; 0 d 0; 0 -d 0; 0 0 d; 0 0 -d];
        Q   = reshape(permute(reshape(pts, [], 1, 3) + reshape(st, 1, [], 3), [2 1 3]), [], 3);
        [~, ~, code] = e1_at(Q, fld);
        if ~isempty(fld.CLI)
            code(code == 5 & confidence_at(Q, fld) < fld.hold_min) = 0;
        end
        c = code(find(code > 0, 1));
        if isempty(c), reason = 'no_direction'; else, names = reason_names(); reason = names{c}; end
end
end

% =============================================================================
function rec = trace_record(P, F, info, q, h, reason, dirname, fld)
% Per-step record of one half-track for debug.trace: the fields of the hinec
% tracker's record (nim_track_diagnose) plus the moving-frames quantities.
n = size(P, 1);
rec = struct('direction', dirname, 'pos', P, 'dir', reshape(F(1:n, 1, :), n, 3), ...
             'fa', fld.FAI(P(:, 1), P(:, 2), P(:, 3)), ...
             'h', [h * ones(n - 1, 1); NaN], 'chord', [sqrt(sum(diff(P, 1, 1) .^ 2, 2)); NaN], ...
             'turn', [rad2deg(info.turn{q}(1:n-1)); NaN], 'flip', false(n, 1), ...
             'drift', info.drift{q}(1:n), 'reanchored', info.reanchored{q}(1:n), ...
             'kappa', info.kappa{q}(1:n), 's', info.s{q}(1:n), 'coasted', info.coasted{q}(1:n), ...
             'guided', info.guided{q}(1:n), 'pulled', info.pulled{q}(1:n), ...
             'confidence', info.confidence{q}(1:n), 'n_steps', n - 1, 'termination', reason);
end

function rec = trace_skipped(x, reason, dirname, fld, conf)
% The zero-step record of a seed that was not tracked; conf, the confidence of a
% seed skipped in the zone (NaN for the other reasons).
rec = struct('direction', dirname, 'pos', x, 'dir', NaN(1, 3), 'fa', fld.FAI(x(1), x(2), x(3)), ...
             'h', NaN, 'chord', NaN, 'turn', NaN, 'flip', false, 'drift', 0, 'reanchored', false, ...
             'kappa', NaN, 's', 0, 'coasted', false, 'guided', false, 'pulled', false, 'confidence', conf, 'n_steps', 0, 'termination', reason);
end

function seed_points = seeds_from_mask(seed_mask, options, dims)
% Seeds on the sub-voxel lattice of nim_seed_offsets (uniform) or jittered
% (random: +-0.2 voxel at density 1, +-0.4 above), as the hinec tracker.
idx = find(seed_mask);
[x, y, z] = ind2sub(dims, idx);
centres = [x y z];
density = max(1, round(double(getdef(options, 'seed_density', 1))));
if strcmpi(string(getdef(options, 'seed_strategy', 'uniform')), 'random')
    jit = ifelse(density <= 1, 0.4, 0.8);
    seed_points = repelem(centres, density, 1) + (rand(size(centres, 1) * density, 3) - 0.5) * jit;
    return
end
off = nim_seed_offsets(density);
seed_points = zeros(size(centres, 1) * size(off, 1), 3);
for k = 1:size(off, 1)
    seed_points((k-1) * size(centres, 1) + (1:size(centres, 1)), :) = centres + off(k, :);
end
end

function v = principal_axis(Dxx, Dyy, Dzz, Dxy, Dxz, Dyz)
% Unit principal eigenvector of symmetric 3x3 matrices, vectorized over rows
% (the closed form of nim_principal_dir: Cardano on the deviatoric part, then
% the null space of D - lambda I from the largest cross product of its rows).
% NaN rows where the matrix is non-finite or degenerate.
n = numel(Dxx);
v = NaN(n, 3);
fin = isfinite(Dxx) & isfinite(Dyy) & isfinite(Dzz) & isfinite(Dxy) & isfinite(Dxz) & isfinite(Dyz);
p1 = Dxy.^2 + Dxz.^2 + Dyz.^2;
qm = (Dxx + Dyy + Dzz) / 3;
diag_case = fin & p1 < 1e-24;
if any(diag_case)
    Dd = [Dxx(diag_case) Dyy(diag_case) Dzz(diag_case)];
    [ds, kord] = sort(Dd, 2, 'descend');
    vd = zeros(nnz(diag_case), 3); vd(sub2ind(size(vd), (1:nnz(diag_case))', kord(:, 1))) = 1;
    tie = (ds(:, 1) - ds(:, 2)) <= 1e-9 * max(1, abs(sum(Dd, 2)));   % the two largest entries tie
    vd(tie, :) = NaN;                                                  % (equal-weight crossing, zero dyadic): no axis
    v(diag_case, :) = vd;
end
gen = fin & ~diag_case;
if ~any(gen), return; end
Dxx = Dxx(gen); Dyy = Dyy(gen); Dzz = Dzz(gen); Dxy = Dxy(gen); Dxz = Dxz(gen); Dyz = Dyz(gen);
p1 = p1(gen); qm = qm(gen);
p2 = (Dxx-qm).^2 + (Dyy-qm).^2 + (Dzz-qm).^2 + 2*p1;
p  = sqrt(p2 / 6);
Bxx = (Dxx-qm)./p; Byy = (Dyy-qm)./p; Bzz = (Dzz-qm)./p; Bxy = Dxy./p; Bxz = Dxz./p; Byz = Dyz./p;
r = (Bxx.*(Byy.*Bzz - Byz.*Byz) - Bxy.*(Bxy.*Bzz - Byz.*Bxz) + Bxz.*(Bxy.*Byz - Byy.*Bxz)) / 2;
r = min(1, max(-1, r));
lam = qm + 2*p.*cos(acos(r)/3);
r1 = [Dxx-lam, Dxy, Dxz]; r2 = [Dxy, Dyy-lam, Dyz]; r3 = [Dxz, Dyz, Dzz-lam];
c1 = cross(r1, r2, 2); c2 = cross(r2, r3, 2); c3 = cross(r3, r1, 2);
n1 = sum(c1.^2, 2); n2 = sum(c2.^2, 2); n3 = sum(c3.^2, 2);
[nb, kb] = max([n1 n2 n3], [], 2);
vg = c1; vg(kb == 2, :) = c2(kb == 2, :); vg(kb == 3, :) = c3(kb == 3, :);
vg = vg ./ sqrt(nb);
vg(p < 1e-12 | nb < 1e-24, :) = NaN;
v(gen, :) = vg;
end

function v = getdef(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

function s = ifelse(c, a, b)
if c, s = a; else, s = b; end
end

function C = map_confidence(file, dims)
% mmf.confidence map (2026-11-27): the confidence read from a volume on the dataset grid, a NIfTI
% (niftiread, stored voxel order, as nim_read) or a MAT file with a variable 'confidence' (or one
% variable only). Non-finite values are no data, as elsewhere.
if ~isfile(file)
    error('mmf:confidence', 'nim_tractography_mmf: mmf.confidence_file ''%s'' does not exist.', file);
end
if endsWith(lower(file), '.mat')
    S = load(file);
    f = fieldnames(S);
    if isfield(S, 'confidence'), C = S.confidence;
    elseif numel(f) == 1,        C = S.(f{1});
    else, error('mmf:confidence', 'nim_tractography_mmf: %s holds no variable ''confidence''.', file);
    end
else
    C = niftiread(file);
end
C = double(C);
sz = size(C); sz(end+1:3) = 1;
d = dims; d(end+1:3) = 1;
if ~isequal(sz(1:3), d(1:3)) || ndims(C) > 3
    error('mmf:confidence', 'nim_tractography_mmf: the confidence map %s is %s, the dataset grid %s.', file, mat2str(sz), mat2str(d(1:3)));
end
end

function C = csd_peak_confidence(nim, ratio)
% The confidence of mmf.confidence csd_peaks (2026-11-27): 1 in a voxel with one CSD
% peak, 0 in a voxel with two or more (a crossing), NaN in a voxel with none. With
% ratio > 0 a peak counts only when its weight is at least ratio times the largest
% of the voxel (nim.peak_w, X x Y x Z x P; the slots beyond nim.npeaks are unused).
np = double(nim.npeaks);
if ratio > 0
    W  = double(nim.peak_w);
    P  = size(W, 4);
    active = reshape(1:P, [1 1 1 P]) <= np;
    Wa = W; Wa(~active) = -Inf;
    w1 = max(Wa, [], 4);
    np = sum(active & W >= ratio * w1, 4);
end
C = double(np == 1);
C(np < 1) = NaN;
end

function PK = peak_table(nim, ratio, tissue, normal)
% The CSD peaks a tract may follow in the zone (mmf.follow csd_peaks, 2026-12-03), as unit
% vectors [voxels x P x 3], NaN in the slots that do not count: beyond nim.npeaks, with a
% weight below ratio times the largest of the voxel (the rule of csd_peak_confidence), zero
% or not finite, or in a voxel that is not tissue. With tractography.planar (normal: the voxel
% axis across the plane) the component along the normal is taken out, as step 2 does for the
% principal axis, and a peak more than 60 degrees out of the plane does not count.
P   = size(nim.peaks, 4);
pk  = reshape(double(nim.peaks), [], P, 3);
np  = double(nim.npeaks(:));
cnt = (1:P) <= np & tissue(:);                      % [voxels x P]
if ratio > 0
    W  = reshape(double(nim.peak_w), [], P);
    Wa = W; Wa(~((1:P) <= np)) = -Inf;
    cnt = cnt & W >= ratio * max(Wa, [], 2);
end
len0 = sqrt(sum(pk .^ 2, 3));
if ~isempty(normal)
    pk(:, :, normal) = 0;
end
len = sqrt(sum(pk .^ 2, 3));
cnt = cnt & isfinite(len0) & len0 > 1e-9 & len >= 0.5 * len0;
pk  = pk ./ max(len, realmin);
pk(repmat(~cnt, [1 1 3])) = NaN;
PK  = pk;
end

function g = highest_peak_guide_at(X, V, fld)
% MMF-4s from every seed (mmf.seed_highest_peak, 2026-12-09; advanceFrame 'Guide'): the largest CSD peak a
% tract with the heading V follows at the rows of X. At each of the eight voxels around the
% point, of the peaks that count (peak_table) and lie within fld.follow_tol of V (modulo
% sign), the one with the largest weight (fld.PW) is taken; ties go to the first. These are
% averaged with the trilinear weights of their voxels, pointing the way V does; NaN where the
% voxels with such a peak hold less than half of the weight of the voxels that have a peak at
% all, or none has one (the rule of peak_guide_at). A peak outside follow_tol is never taken,
% however large: the tract does not turn onto another bundle at a crossing.
n = size(X, 1);
g = NaN(n, 3);
ok = all(isfinite(X), 2) & all(isfinite(V), 2) & all(X >= 1, 2) & all(X <= fld.dims, 2);
if ~any(ok), return; end
x  = X(ok, :);
v  = V(ok, :) ./ sqrt(sum(V(ok, :) .^ 2, 2));
x0 = min(floor(x), max(fld.dims - 1, 1));
fr = x - x0;
ca = cos(min(fld.follow_tol, pi / 2));
acc = zeros(size(x)); wuse = zeros(size(x, 1), 1); wall = wuse;
for c = 0:7
    off = [bitand(c, 1), bitand(c, 2) / 2, bitand(c, 4) / 4];
    vox = min(x0 + off, fld.dims);
    w   = prod(1 - off + (2 * off - 1) .* fr, 2);   % the trilinear weight of the voxel
    li  = sub2ind(fld.dims, vox(:, 1), vox(:, 2), vox(:, 3));
    bestW = -Inf(size(w)); bp = zeros(size(x)); has = false(size(w));
    for p = 1:size(fld.PK, 2)
        pk = reshape(fld.PK(li, p, :), [], 3);
        pw = fld.PW(li, p);
        al = sum(pk .* v, 2);
        s  = sign(al); s(s == 0) = 1;
        has = has | isfinite(al);
        take = isfinite(al) & abs(al) >= ca & pw > bestW;   % within follow_tol and larger than the one kept
        bp(take, :)    = s(take, 1) .* pk(take, :);
        bestW(take, 1) = pw(take, 1);
    end
    has = has & w > 0;
    use = has & isfinite(bestW);
    wall(has, 1) = wall(has, 1) + w(has, 1);
    acc(use, :)  = acc(use, :) + w(use, 1) .* bp(use, :);
    wuse(use, 1) = wuse(use, 1) + w(use, 1);
end
na   = sqrt(sum(acc .^ 2, 2));
good = wuse > 0 & wuse >= 0.5 * wall & na > 1e-6;
gi   = NaN(size(x));
gi(good, :) = acc(good, :) ./ na(good, 1);
g(ok, :) = gi;
end

function g = peak_guide_at(X, V, fld)
% The CSD peak a tract with the heading V may follow at the rows of X (mmf.follow csd_peaks,
% 2026-12-03; advanceFrame 'Guide'). At each of the eight voxels around the point the peak
% nearest V (modulo sign) among those that count (peak_table) is taken, and the peaks that lie
% within fld.follow_tol of V are averaged with the trilinear weights of their voxels, pointing
% the way V does. NaN where the voxels with such a peak hold less than half of the weight of
% the voxels that have a peak at all (the others disagree with the heading), or none has one.
n = size(X, 1);
g = NaN(n, 3);
ok = all(isfinite(X), 2) & all(isfinite(V), 2) & all(X >= 1, 2) & all(X <= fld.dims, 2);
if ~any(ok), return; end
x  = X(ok, :);
v  = V(ok, :) ./ sqrt(sum(V(ok, :) .^ 2, 2));
x0 = min(floor(x), max(fld.dims - 1, 1));
fr = x - x0;
ca = cos(min(fld.follow_tol, pi / 2));
acc = zeros(size(x)); wuse = zeros(size(x, 1), 1); wall = wuse;
for c = 0:7
    off = [bitand(c, 1), bitand(c, 2) / 2, bitand(c, 4) / 4];
    vox = min(x0 + off, fld.dims);
    w   = prod(1 - off + (2 * off - 1) .* fr, 2);   % the trilinear weight of the voxel
    li  = sub2ind(fld.dims, vox(:, 1), vox(:, 2), vox(:, 3));
    best = -Inf(size(w)); bp = zeros(size(x));
    for p = 1:size(fld.PK, 2)
        pk = reshape(fld.PK(li, p, :), [], 3);
        al = sum(pk .* v, 2);
        s  = sign(al); s(s == 0) = 1;
        take = abs(al) > best;                      % false where the slot does not count (NaN)
        bp(take, :)   = s(take, 1) .* pk(take, :);  % (two subscripts: a single query point keeps its shape)
        best(take, 1) = abs(al(take, 1));
    end
    has = isfinite(best) & w > 0;
    use = has & best >= ca;
    wall(has, 1) = wall(has, 1) + w(has, 1);
    acc(use, :)  = acc(use, :) + w(use, 1) .* bp(use, :);
    wuse(use, 1) = wuse(use, 1) + w(use, 1);
end
na   = sqrt(sum(acc .^ 2, 2));
good = wuse > 0 & wuse >= 0.5 * wall & na > 1e-6;
gi   = NaN(size(x));
gi(good, :) = acc(good, :) ./ na(good, 1);
g(ok, :) = gi;
end

function small = small_zone_clusters(Z, m, normal)
% The voxels of Z in clusters of fewer than m voxels; neighbours share a face, and with a
% plane (normal: the voxel axis along its normal) only within that plane. Flood fill, no
% toolbox.
dims = size(Z); if numel(dims) < 3, dims(3) = 1; end
off = [eye(3); -eye(3)];
if ~isempty(normal), off(abs(off(:, normal)) > 0, :) = []; end
lab = zeros(dims); small = false(dims); nl = 0;
idx = find(Z);
for s0 = idx(:)'
    if lab(s0), continue; end
    nl = nl + 1; lab(s0) = nl; q = s0; h = 1;
    while h <= numel(q)
        [i, j, k] = ind2sub(dims, q(h)); h = h + 1;
        for r = 1:size(off, 1)
            p = [i j k] + off(r, :);
            if any(p < 1) || any(p > dims), continue; end
            t = sub2ind(dims, p(1), p(2), p(3));
            if Z(t) && ~lab(t), lab(t) = nl; q(end + 1) = t; end %#ok<AGROW>
        end
    end
    if numel(q) < m, small(q) = true; end
end
end
