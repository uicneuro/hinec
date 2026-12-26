function txt = nim_describe_tracker_input(nim, options, algorithm, out_file)
% nim_describe_tracker_input: Log EXACTLY what a tracker is handed at step 4.
%
%   txt = nim_describe_tracker_input(nim, options, algorithm)
%   txt = nim_describe_tracker_input(nim, options, algorithm, out_file)
%
% runTractography calls this immediately before dispatching to the tracker, so
% the log of every run (and <run_dir>/tractography/tracker_input.txt) records
% the two arguments the tracker receives - every nim field and every option,
% with its class, size, where it came from and what it means - followed by the
% contract the tracker must satisfy on the way back.
%
% This exists so that someone writing a NEW tracker can read one run log and
% know the data structure they will be given, without reverse-engineering
% runTractography, nim_field and nim_config_to_options. The same tables, with
% layouts and worked examples, are in docs/TRACKER_INTERFACE.md; this function
% is the executable, always-current version of that document.
%
% Anything present that is not in the dictionaries below is printed as
% "(undocumented)" rather than hidden: an undocumented field in the hand-off is
% a defect in the boundary, and the log should say so.

if nargin < 3 || isempty(algorithm), algorithm = ''; end
if nargin < 4, out_file = ''; end

L = {};

% ---------------------------------------------------------------- the call
L = put(L, '=== Tracker input (step 4 hand-off) ===');
L = put(L, 'Call: [tracks, meta] = nim_tractography_%s(nim, options)', lower(char(string(algorithm))));
L = put(L, 'Coordinates: voxel space, 1-based (voxel (1,1,1) is centred at [1 1 1]);');
L = put(L, '             positions and step sizes are in VOXELS, angles in degrees.');
L = put(L, '');

% ---------------------------------------------------------------- nim
L = put(L, '--- nim: fields present (%d) ---', numel(fieldnames(nim)));
[groups, dict] = nim_dictionary();
present = fieldnames(nim);
seen = false(size(present));
for g = 1:numel(groups)
    names = groups(g).fields;
    rows = {};
    for k = 1:numel(names)
        idx = find(strcmp(present, names{k}), 1);
        if isempty(idx), continue; end
        seen(idx) = true;
        rows(end+1, :) = {names{k}, describe_value(nim.(names{k})), dict.(names{k})}; %#ok<AGROW>
    end
    if isempty(rows), continue; end
    L = put(L, '[%s]', groups(g).title);
    L = put_rows(L, rows);
end
extra = present(~seen);
if ~isempty(extra)
    L = put(L, '[other - undocumented, not read by any shipped tracker]');
    rows = cell(numel(extra), 3);
    for k = 1:numel(extra)
        rows(k, :) = {extra{k}, describe_value(nim.(extra{k})), '(undocumented)'};
    end
    L = put_rows(L, rows);
end
L = put(L, '');

% ---------------------------------------------------------------- options
L = put(L, '--- options: fields present (%d) ---', numel(fieldnames(options)));
L = put(L, 'Flat option name <- config key it came from : meaning. Values as handed over.');
[ogroups, odict] = options_dictionary();
present = fieldnames(options);
seen = false(size(present));
for g = 1:numel(ogroups)
    names = ogroups(g).fields;
    rows = {};
    for k = 1:numel(names)
        idx = find(strcmp(present, names{k}), 1);
        if isempty(idx), continue; end
        seen(idx) = true;
        d = odict.(names{k});
        rows(end+1, :) = {names{k}, format_value(options.(names{k})), sprintf('<- %s : %s', d{1}, d{2})}; %#ok<AGROW>
    end
    if isempty(rows), continue; end
    L = put(L, '[%s]', ogroups(g).title);
    L = put_rows(L, rows);
end
extra = present(~seen);
if ~isempty(extra)
    L = put(L, '[other - undocumented]');
    rows = cell(numel(extra), 3);
    for k = 1:numel(extra)
        rows(k, :) = {extra{k}, format_value(options.(extra{k})), '(undocumented)'};
    end
    L = put_rows(L, rows);
end
L = put(L, '');

% ---------------------------------------------------------------- output contract
L = put(L, '--- output contract (what the tracker must return) ---');
L = put(L, 'tracks : cell {T x 1}. tracks{t} is an N_t x 3 double of voxel coordinates,');
L = put(L, '         one row per point, ordered [backward half reversed; seed; forward half]');
L = put(L, '         so that the polyline reads end-to-end. Keep a track only if its');
L = put(L, '         chord length sum(|diff|) >= options.min_length; drop the rest.');
L = put(L, 'meta   : struct (may be empty). Recognised fields:');
L = put(L, '         seed_index  1 x T  index into the seed list of each KEPT track');
L = put(L, '         seed_points T x 3  the seed position of each kept track');
L = put(L, '         n_seeds     scalar number of seeds attempted');
L = put(L, '         trace       optional per-step record (see debug.trace)');
L = put(L, 'runTractography then applies the ROI filter (step 5), decimates to');
L = put(L, 'output.arc_step, and saves tracks/options/elapsed_time/algorithm/track_meta.');
L = put(L, '=======================================');

txt = strjoin(L, newline);
fprintf('%s\n', txt);

if ~isempty(out_file)
    fid = fopen(out_file, 'w');
    if fid > 0
        fprintf(fid, '%s\n', txt);
        fclose(fid);
        fprintf('Tracker input description written to %s\n', out_file);
    else
        warning('nim_describe_tracker_input:write', 'Could not write %s', out_file);
    end
end
end

% =========================================================================
function L = put(L, varargin)
    L{end+1, 1} = sprintf(varargin{:});
end

function L = put_rows(L, rows)
% Three aligned columns: name, class/size or value, meaning.
    w1 = max(cellfun(@length, rows(:, 1)));
    w2 = max(cellfun(@length, rows(:, 2)));
    for k = 1:size(rows, 1)
        L{end+1, 1} = sprintf('  %-*s  %-*s  %s', w1, rows{k, 1}, w2, rows{k, 2}, rows{k, 3});
    end
end

function s = describe_value(v)
    sz = size(v);
    s = sprintf('%s [%s]', class(v), strjoin(arrayfun(@(d) sprintf('%d', d), sz, 'uni', 0), ' '));
    if isa(v, 'containers.Map'), s = sprintf('containers.Map (%d keys)', v.Count); end
end

function s = format_value(v)
% Options are mostly scalars and short strings; print those verbatim so the log
% is a record of the run. Anything bigger is summarised by class and size.
    if ischar(v) || isstring(v)
        s = sprintf('''%s''', char(string(v)));
    elseif islogical(v) && isscalar(v)
        if v, s = 'true'; else, s = 'false'; end
    elseif isnumeric(v) && isempty(v)
        s = '[]';
    elseif isnumeric(v) && numel(v) <= 6
        s = mat2str(v, 6);
    elseif iscell(v)
        if isempty(v)
            s = '{}';
        elseif all(cellfun(@(c) ischar(c) || isstring(c), v)) && numel(v) <= 8
            s = ['{' strjoin(cellfun(@(c) char(string(c)), v(:)', 'uni', 0), ', ') '}'];
        else
            s = sprintf('cell {%d}', numel(v));
        end
    elseif isstruct(v) && isscalar(v)
        names=fieldnames(v); values=cell(size(names));
        for i=1:numel(names),values{i}=[names{i} '=' format_value(v.(names{i}))];end
        s=['{' strjoin(values', ', ') '}'];
    elseif isstruct(v)
        s = sprintf('struct (%d fields)', numel(fieldnames(v)));
    else
        s = describe_value(v);
    end
end

% =========================================================================
function [groups, d] = nim_dictionary()
% What each nim field is. Layouts: X Y Z are the volume dimensions; the trailing
% dimensions are documented per field. Only fields actually read by a shipped
% tracker or needed to interpret one are described.
    d = struct();
    % dataset - written by main.m, on disk, independent of config.tractography
    d.hdr        = 'NIfTI header (niftiinfo): ImageSize, PixelDimensions, Transform (voxel->world affine)';
    d.xdim       = 'volume size along X'; d.ydim = 'along Y'; d.zdim = 'along Z';
    d.size3      = 'xdim*ydim*zdim';
    d.img        = '[X Y Z V] raw DWI signal, V volumes (b0 + diffusion weighted)';
    d.bval       = '[V 1] b-value of each volume';
    d.bvec       = '[V 3] gradient direction of each volume (unit)';
    d.size_b0    = 'number of b0 volumes'; d.size_bi = 'number of diffusion-weighted volumes';
    d.img_b0     = '[X Y Z] mean b0 image'; d.img_bi = '[X Y Z size_bi] diffusion-weighted volumes only';
    d.thrsh_b0   = 'b-value below which a volume counts as b0';
    d.mask       = '[X Y Z] brain mask, 1 inside. Tracking stops on leaving it (mmf: with mmf_mask_stop, the default since 2026-11-27; without it the tract runs on straight)';
    d.DT         = '[X Y Z 6] diffusion tensor as [Dxx Dyy Dzz Dxy Dyz Dxz] (nim_reshape_d)';
    d.evec       = '[X Y Z 3 3] eigenvectors: evec(x,y,z,:,k) is the k-th, k=1 principal. Sign is ARBITRARY (a line field). With tractography.planar the principal one arrives without its component along the normal of the plane';
    d.eval       = '[X Y Z 3] eigenvalues, descending. [0 0 0] where the fit was skipped (mask edge)';
    d.FA         = '[X Y Z] fractional anisotropy in [0,1]; the termination criterion (mmf: with mmf_fa_stop, the default since 2026-12-01)';
    d.parcellation_mask      = '[X Y Z] region label per voxel (0 = none); used for ROI seeding / filtering';
    d.parcellation_mask_file = 'path of the label volume';
    d.atlas_labels           = 'label index -> name for parcellation_mask';
    d.parcellation_mask_jhu  = '[X Y Z] JHU atlas labels (kept when a bundle-ROI parcellation replaced the atlas)';
    d.atlas_labels_jhu       = 'label index -> name for parcellation_mask_jhu';
    d.atlas_type             = 'which atlas/parcellation source is active';
    d.roi_masks  = 'name -> [X Y Z] logical bundle masks (ISMRM scoring ROIs), read by nim_roi_mask';
    d.roi_source = 'directory the roi_masks came from';
    d.wm_mask    = '[X Y Z] white-matter probability/mask (ACT)';
    d.gm_mask    = '[X Y Z] grey-matter mask (ACT: a track ending here is KEPT)';
    d.csf_mask   = '[X Y Z] CSF mask (ACT: a track entering here is DISCARDED)';
    d.wm_mask_file = 'path'; d.gm_mask_file = 'path'; d.csf_mask_file = 'path';
    % direction field - built per run by nim_field (step 2)
    d.peaks      = '[X Y Z P 3] CSD FOD peak directions, unit, largest first; P = csd.max_peaks';
    d.npeaks     = '[X Y Z] how many of the P peaks are valid at each voxel';
    d.peak_w     = '[X Y Z P] FOD amplitude of each peak';
    d.fod_sh     = '[X Y Z C] FOD spherical-harmonic coefficients (csd.lmax)';

    groups = struct('title', {}, 'fields', {});
    groups(end+1) = struct('title', 'dataset - from main.m, on disk, config-independent', ...
        'fields', {{'hdr','xdim','ydim','zdim','size3','img','bval','bvec','size_b0','size_bi', ...
                    'img_b0','img_bi','thrsh_b0','mask','DT','evec','eval','FA', ...
                    'parcellation_mask','parcellation_mask_file','atlas_labels', ...
                    'parcellation_mask_jhu','atlas_labels_jhu','atlas_type','roi_masks','roi_source', ...
                    'wm_mask','gm_mask','csf_mask','wm_mask_file','gm_mask_file','csf_mask_file'}});
    groups(end+1) = struct('title', 'direction field - nim_field, step 2, per run (field: csd)', ...
        'fields', {{'peaks','npeaks','peak_w','fod_sh'}});
end

function [groups, d] = options_dictionary()
% Flat option name -> {config key, meaning}. The flat names are what
% nim_config_to_options emits and the trackers read; the config keys are the
% schema paths (nim_config_schema) so the log can be traced back to the YAML.
    d = struct();
    d.algorithm  = {'tractography.algorithm', 'which tracker runTractography dispatches to'};
    d.field      = {'tractography.field', 'direction source: dti (nim.evec) | csd (nim.peaks)'};
    d.planar     = {'tractography.planar', 'step 2: none | xy | xz | yz - the principal eigenvector has lost its component along the normal of that plane (a flat phantom); nothing to do for a tracker that follows the axis, and one that differentiates it across the plane leaves that derivative out (nim_tractography_mmf: its connection)'};
    d.integrator        = {'tractography.integrator.method', 'stepping scheme name: euler | rk2 | rk4 | rkf45'};
    d.integration_order = {'tractography.integrator.method', 'same choice as a number: 1 | 2 | 4 | 5 (legacy selector, NOT an order claim)'};
    d.step_size    = {'tractography.integrator.step', 'step h in voxels (initial step for rkf45)'};
    d.adaptive_step = {'tractography.integrator.adaptive', 'rkf45 only: adapt h to the error estimate'};
    d.rkf_tolerance = {'tractography.integrator.tolerance', 'rkf45 only: local error tolerance in voxels'};
    d.step_min      = {'tractography.integrator.step_min', 'rkf45 only: smallest h'};
    d.step_max      = {'tractography.integrator.step_max', 'rkf45 only: largest h'};
    d.rkf_safety    = {'tractography.integrator.safety', 'rkf45 only: safety factor on the step update'};
    d.interp_method = {'tractography.interpolation.method', 'kernel for the direction field: trilinear (C0) | cubic (C1) | spline (C2)'};
    d.upsample      = {'tractography.interpolation.upsample', 'sample the field on a grid of spacing 1/upsample before interpolating'};
    d.seed_density      = {'tractography.seeding.density', 'seeds per seeded voxel (nim_seed_offsets places them)'};
    d.seed_strategy     = {'tractography.seeding.strategy', 'uniform (deterministic lattice) | random (jittered)'};
    d.seed_fa_threshold = {'tractography.seeding.fa_min', 'voxels below this FA were excluded from seed_mask'};
    d.seed_cl_min       = {'tractography.seeding.cl_min', 'voxels with tensor CL = (l1-l2)/l1 at or below this were excluded from seed_mask (0 = off)'};
    d.seed_coherence_min = {'tractography.seeding.coherence_min', 'voxels whose principal-direction coherence (largest eigenvalue of the 3x3x3 mean v1*v1'') is at or below this were excluded from seed_mask (0 = off)'};
    d.seed_roi          = {'tractography.seeding.roi', 'atlas regions the seeds were restricted to ({} = whole brain)'};
    d.seed_roi_dilate   = {'tractography.seeding.roi_dilate', 'dilation applied to those regions'};
    d.seed_mask     = {'(built in runTractography step 3)', '[X Y Z] logical: seed inside these voxels. THE seed input - the tracker generates seed points from it'};
    d.seed_roi_info = {'(built in runTractography step 3)', 'voxel counts of the ROI seed mask at each masking stage'};
    d.termination_fa = {'tractography.termination.fa_min', 'stop when interpolated FA drops below this (mmf: with mmf_fa_stop, the default since 2026-12-01)'};
    d.termination_fa_mode = {'tractography.termination.fa_mode', 'absolute: termination_fa = fa_min | percentile: termination_fa was resolved per scan from this scan''s in-mask FA'};
    d.termination_fa_percentile = {'tractography.termination.fa_percentile', 'percentile used when fa_mode = percentile'};
    d.termination_fa_config = {'(runTractography step 1b)', 'configured fa_min, kept when fa_mode = percentile replaced it'};
    d.angle_thresh   = {'tractography.termination.angle_max', 'max turn in DEGREES PER VOXEL OF ARC (min radius 57.3/angle_max voxels)'};
    d.min_length     = {'tractography.termination.min_arc', 'discard tracks whose chord length is below this (voxels)'};
    d.max_arc        = {'tractography.termination.max_arc', 'stop a half-track after this arc length (voxels)'};
    d.max_steps      = {'(derived) ceil(max_arc / step)', 'the same limit as a step count'};
    d.act_enabled = {'tractography.act', 'ACT requested. Trackers decide from whether the masks below are non-empty'};
    d.wm_mask  = {'(nim.wm_mask, step 3b)', '[X Y Z] or [] - white matter'};
    d.gm_mask  = {'(nim.gm_mask, step 3b)', '[X Y Z] or [] - grey matter: a half-track ending here is kept'};
    d.csf_mask = {'(nim.csf_mask, step 3b)', '[X Y Z] or [] - CSF: a half-track entering here is discarded'};
    d.include_roi       = {'tractography.filter.include_roi', 'step 5, after tracking: keep tracks touching these regions'};
    d.exclude_roi       = {'tractography.filter.exclude_roi', 'step 5: discard tracks touching these'};
    d.roi_filter_mode   = {'tractography.filter.mode', 'step 5: all | any of the include regions'};
    d.roi_filter_dilate = {'tractography.filter.roi_dilate', 'step 5: dilation of the filter masks'};
    d.endpoints_in = {'tractography.filter.endpoints_in', 'step 5: endpoint test, one end in each of two regions'};
    d.contained_in = {'tractography.filter.contained_in', 'step 5: every point inside these regions'};
    d.any_in       = {'tractography.filter.any_in', 'step 5: at least one point inside these regions'};
    d.length       = {'tractography.filter.length', 'step 5: [min max] track length in mm'};
    d.length_x = {'tractography.filter.length_x', 'step 5: [min max] net x displacement, mm'};
    d.length_y = {'tractography.filter.length_y', 'step 5: net y, mm'};
    d.length_z = {'tractography.filter.length_z', 'step 5: net z, mm'};
    d.length_x_abs = {'tractography.filter.length_x_abs', 'step 5: [min max] total x travel, mm'};
    d.length_y_abs = {'tractography.filter.length_y_abs', 'step 5: total y, mm'};
    d.length_z_abs = {'tractography.filter.length_z_abs', 'step 5: total z, mm'};
    d.csd_lmax         = {'tractography.csd.lmax', 'used by nim_field (step 2) to build nim.peaks; not read by trackers'};
    d.csd_peaks_file   = {'tractography.csd.peaks_file', 'optional external peak MAT loaded by nim_field (step 2); empty uses native CSD'};
    d.csd_max_peaks    = {'tractography.csd.max_peaks', 'P, the peak dimension of nim.peaks'};
    d.csd_peak_thresh  = {'tractography.csd.peak_thresh', 'relative amplitude below which a peak is dropped'};
    d.csd_peak_min_sep = {'tractography.csd.peak_min_sep', 'minimum angle between peaks (degrees)'};
    d.csd_n_iter       = {'tractography.csd.n_iter', 'CSD iterations'};
    d.csd_super_resolution = {'tractography.csd.super_resolution', 'true: an lmax above what the DW directions allow is fitted super-resolved rather than lowered'};
    d.stitching = {'tractography.stitching', 'Short-fragment geometry and bounded endpoint graph options; see docs/STITCHING.md'};
    d.mmf_mode           = {'tractography.mmf.mode', 'mmf only: transport | reanchor | adaptive (how the carried frame relates to the data frame; advanceFrame ''Mode'')'};
    d.mmf_reanchor_tol   = {'tractography.mmf.reanchor_tol', 'mmf only: drift tolerance of the adaptive mode, radians'};
    d.mmf_gradient_delta = {'tractography.mmf.gradient_delta', 'mmf only: central-difference step (voxels) for the connection components'};
    d.mmf_connection     = {'tractography.mmf.connection', 'mmf only: nodal (connection at the voxel nodes, interpolated) | derivative (central difference of the interpolated field)'};
    d.mmf_max_turn       = {'tractography.mmf.max_turn', 'mmf only: MaxTurn, radians per step (0 = from angle_max)'};
    d.mmf_hold           = {'tractography.mmf.hold', 'mmf only: march (MMF-4s, the default; none and hold are accepted too): how a tract crosses degenerate data; reads nim.eval'};
    d.mmf_hold_min       = {'tractography.mmf.hold_min', 'mmf only: linear shape CL below which the data are degenerate (advanceFrame ''HoldMin'')'};
    d.mmf_hold_k         = {'tractography.mmf.hold_k', 'mmf only: trusted nodes the coast starts from, the buffer (advanceFrame ''HoldK''; default 18 since 2026-12-04, MMF-4s)'};
    d.mmf_hold_guard     = {'tractography.mmf.hold_guard', 'mmf only: erosion radius of the confidence, voxels'};
    d.mmf_coast_max      = {'tractography.mmf.coast_max', 'mmf only: longest coast, voxels of arc'};
    d.mmf_agree_tol      = {'tractography.mmf.agree_tol', 'mmf only: with hold or march, radians: a tract coming out of the zone is re-anchored only where the data''s axis is within this angle of its heading and coasts on elsewhere (default 0.6 since 2026-12-04, MMF-4s; Inf = always re-anchored)'};
    d.mmf_follow         = {'tractography.mmf.follow', 'mmf only: with hold or march, what a tract follows in the zone: none (default, it coasts on its buffer) or csd_peaks (the CSD peak nearest its heading, where one lies within follow_tol; with march and confidence csd_peaks this is MMF-4c)'};
    d.mmf_follow_tol     = {'tractography.mmf.follow_tol', 'mmf only, with follow csd_peaks: radians, the largest angle between the heading and a CSD peak at which the peak is followed (default 0.6)'};
    d.mmf_exit_tol       = {'tractography.mmf.exit_tol', 'mmf only: OBSOLETE since 2026-11-23, ignored (no exit test; was the largest drift, radians, of a tract leaving the zone)'};
    d.mmf_exit_delay     = {'tractography.mmf.exit_delay', 'mmf only: OBSOLETE since 2026-11-23, ignored (no coast beyond the zone; was the arc of coast beyond its edge, voxels)'};
    d.mmf_seed_trusted   = {'tractography.mmf.seed_trusted', 'mmf only: with hold or march, true = a seed whose confidence is below hold_min is not tracked (seeds_skipped: zone); default true'};
    d.mmf_mask_stop      = {'tractography.mmf.mask_stop', 'mmf only: true = a half-track ends at its last node inside the propagation mask (outside_mask); default true'};
    d.mmf_fa_ext         = {'tractography.mmf.fa_ext', 'mmf only, with mmf_fa_stop: arc in voxels a half-track keeps past its last node above the FA floor, ending at a node below mmf_fa_ext_min; 0 = off (default)'};
    d.mmf_fa_ext_min     = {'tractography.mmf.fa_ext_min', 'mmf only: the lower FA floor that ends the extension mmf_fa_ext (default 0)'};
    d.seed_mask_file     = {'tractography.seeding.mask_file', 'volume on the dataset grid whose nonzero voxels are the seed voxels ('''' = none, the default)'};
    d.mmf_fa_stop        = {'tractography.mmf.fa_stop', 'mmf only: true = a half-track ends at its last node before the first one below the FA floor termination_fa (fa); default true'};
    d.mmf_confidence     = {'tractography.mmf.confidence', 'mmf only: the confidence of the hold scheme, cl_csd (default, MMF-4s: untrusted only where CL is below hold_min and the CSD has two or more peaks, the overlap of the two zones; the zone of cl where the dataset has no CSD peaks), cl (CL of the tensor alone), csd_peaks (1 for one CSD peak, 0 for two or more), cp (0 where the planar shape CP of the tensor is above cp_thresh) or map (the volume in mmf.confidence_file)'};
    d.mmf_confidence_file = {'tractography.mmf.confidence_file', 'mmf only, with confidence map: the confidence volume (NIfTI or MAT) on the dataset grid'};
    d.mmf_cp_thresh      = {'tractography.mmf.cp_thresh', 'mmf only, with confidence cp: a voxel is in the zone where CP = (lambda_2 - lambda_3)/lambda_1 is above this (default 0.04)'};
    d.mmf_peak_ratio     = {'tractography.mmf.peak_ratio', 'mmf only, with cl_csd or csd_peaks: a peak counts when its weight is at least this fraction of the largest (default 0.5; 0 = every peak)'};
    d.mmf_seed_follow    = {'tractography.mmf.seed_follow', 'mmf only: with hold or march, true = every seed is tracked and a seed in the zone reads the data like MMF-4a until its first trusted node (default false)'};
    d.mmf_seed_peak      = {'tractography.mmf.seed_peak', 'mmf only: with seed_follow and follow csd_peaks, a seed in the zone starts on its largest CSD peak and follows the peaks until trusted (default true)'};
    d.mmf_seed_highest_peak = {'tractography.mmf.seed_highest_peak', 'mmf only: MMF-4s from every seed: every seed is tracked; a seed in the zone starts on its largest CSD peak and follows the largest peak within follow_tol of its heading until its first trusted node, then MMF-4s (schema default true since 2026-12-14; ignored with follow csd_peaks; off without CSD peaks)'};
    d.mmf_coast_pull = {'tractography.mmf.coast_pull', 'mmf only, with the hold scheme and follow none: a coasting node turns its heading this fraction per voxel of arc toward the CSD peak nearest it, within follow_tol (schema default 0.25 since 2026-12-14; 0 = plain coast)'};
    d.mmf_zone_min_cluster = {'tractography.mmf.zone_min_cluster', 'mmf only, with the hold scheme: zone clusters (face neighbours, in the plane with planar) of fewer voxels are trusted (default 0 = off)'};
    d.mmf_seed_fill_buffer = {'tractography.mmf.seed_fill_buffer', 'mmf only: with seed_highest_peak, a zone seed follows the largest peak only until the buffer is full (hold_k), then coasts on it until trusted (schema default true since 2026-12-14)'};
    d.mmf_seed_borrow    = {'tractography.mmf.seed_borrow', 'mmf only: scheme 3: every seed is tracked in two passes, a seed in the zone borrows heading and curvature from the nearest node of a tract from trusted seeds (a trial; default false)'};
    d.mmf_seed_grace     = {'tractography.mmf.seed_grace', 'mmf only: with hold or march, voxels of arc from the seed over which the data are read whatever the confidence (default 0 = none)'};
    d.trace     = {'tractography.debug.trace', 'record a per-step trace (position, direction, FA, turn, stop reason) into meta.trace'};
    d.trace_max = {'tractography.debug.trace_max', 'how many seeds to trace, sampled evenly (0 = all)'};
    d.output_arc_step   = {'tractography.output.arc_step', 'step 6: resample saved tracks to this arc spacing (0 = keep every step)'};
    d.enable_diagnostics = {'tractography.diagnostics', 'extra per-run statistics in the log'};

    groups = struct('title', {}, 'fields', {});
    groups(end+1) = struct('title', 'identity', 'fields', {{'algorithm','field'}});
    groups(end+1) = struct('title', 'integrator', 'fields', {{'integrator','integration_order','step_size', ...
        'adaptive_step','rkf_tolerance','step_min','step_max','rkf_safety'}});
    groups(end+1) = struct('title', 'interpolation', 'fields', {{'interp_method','upsample'}});
    groups(end+1) = struct('title', 'seeding', 'fields', {{'seed_mask','seed_density','seed_strategy', ...
        'seed_fa_threshold','seed_cl_min','seed_coherence_min','seed_roi','seed_roi_dilate','seed_roi_info','seed_mask_file'}});
    groups(end+1) = struct('title', 'termination', 'fields', {{'termination_fa','termination_fa_mode','termination_fa_percentile','termination_fa_config','angle_thresh','min_length','max_arc','max_steps'}});
    groups(end+1) = struct('title', 'ACT', 'fields', {{'act_enabled','wm_mask','gm_mask','csf_mask'}});
    groups(end+1) = struct('title', 'field construction (consumed in step 2, not by the tracker)', 'fields', ...
        {{'planar','csd_lmax','csd_peaks_file','csd_max_peaks','csd_peak_thresh','csd_peak_min_sep','csd_n_iter'}});
    groups(end+1) = struct('title', 'mmf', 'fields', {{'mmf_mode','mmf_reanchor_tol','mmf_gradient_delta','mmf_connection','mmf_max_turn','mmf_hold','mmf_hold_min','mmf_hold_k','mmf_hold_guard','mmf_coast_max','mmf_agree_tol','mmf_follow','mmf_follow_tol','mmf_exit_tol','mmf_exit_delay','mmf_seed_trusted','mmf_seed_follow','mmf_seed_highest_peak','mmf_seed_fill_buffer','mmf_coast_pull','mmf_zone_min_cluster','mmf_seed_peak','mmf_seed_borrow','mmf_seed_grace','mmf_mask_stop','mmf_fa_stop','mmf_fa_ext','mmf_fa_ext_min','mmf_confidence','mmf_peak_ratio','mmf_cp_thresh','mmf_confidence_file'}});
    groups(end+1) = struct('title', 'stitching', 'fields', {{'stitching'}});
    groups(end+1) = struct('title', 'post-processing (steps 5-6, not read by the tracker)', 'fields', ...
        {{'include_roi','exclude_roi','roi_filter_mode','roi_filter_dilate','endpoints_in','contained_in','any_in', ...
          'length','length_x','length_y','length_z','length_x_abs','length_y_abs','length_z_abs','output_arc_step'}});
    groups(end+1) = struct('title', 'debug', 'fields', {{'trace','trace_max','enable_diagnostics'}});
end
