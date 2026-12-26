function runTractography(data_path, varargin)
% runTractography: Entry point for DTI tractography with algorithm selection
%
% Usage:
%   % Standard FACT tractography (default)
%   runTractography('sample_parcellated.mat')
%   runTractography('sample_parcellated.mat', 'standard')
%
%   % HINEC high-order tractography (interpolation + RK4 + ACT)
%   runTractography('sample_parcellated.mat', 'hinec')
%
%   % IronTract Challenge mode (generates tracks + submission files)
%   runTractography('data.mat', 'IronTract', 'injection.nii.gz', 'submissions/')
%
% Arguments:
%   data_path - Path to .mat file with nim structure
%   algorithm - 'standard' (FACT) or 'hinec' (high-order) [default: 'standard']
%   'IronTract' - Optional flag to enable IronTract Challenge submission
%   injection_file - Path to injection site mask (required if IronTract enabled)
%   output_dir - Output directory for submissions (required if IronTract enabled)
%
% Examples:
%   % Standard FACT tractography
%   runTractography('processed.mat', 'standard');
%
%   % HINEC high-order tractography
%   runTractography('processed.mat', 'hinec');
%
%   % IronTract Challenge with standard algorithm
%   main('ironTract/sub-MR243', 'ironTract.mat');
%   runTractography('ironTract.mat', 'IronTract', 'ironTract/injection.nii.gz', 'ironTract_submissions/');

if nargin < 1
    data_path = 'sample_parcellated.mat';
end

% Parse arguments
algorithm = 'standard';  % Default to standard FACT
enable_irontract = false;
injection_file = '';
irontract_output_dir = '';
config = struct();
use_config = false;
run_info = struct();

if nargin >= 2
    arg1 = varargin{1};

    % Check if first argument is YAML config structure
    if isstruct(arg1) && isfield(arg1, 'tractography')
        config = arg1;
        use_config = true;
        fprintf('Using YAML configuration for tractography\n');

        % Extract algorithm from config
        if isfield(config.tractography, 'algorithm')
            algorithm = lower(config.tractography.algorithm);
        end

        % Check for run_info in second varargin
        if nargin >= 3 && isstruct(varargin{2}) && isfield(varargin{2}, 'run_dir')
            run_info = varargin{2};
            fprintf('Using run directory: %s\n', run_info.run_dir);
        end
    elseif isstruct(arg1) && isfield(arg1, 'run_dir')
        % First argument is run_info structure
        run_info = arg1;
        fprintf('Using run directory: %s\n', run_info.run_dir);
    elseif strcmpi(arg1, 'standard') || strcmpi(arg1, 'hinec') || strcmpi(arg1, 'mmf')
        % Legacy: algorithm selection string
        algorithm = lower(arg1);
    elseif strcmpi(arg1, 'IronTract')
        % IronTract mode
        enable_irontract = true;
        if nargin < 4
            error('IronTract mode requires: runTractography(data_path, ''IronTract'', injection_file, output_dir)');
        end
        injection_file = varargin{2};
        irontract_output_dir = varargin{3};
    else
        error('Invalid argument. Use YAML config, ''standard'', ''hinec'', or ''IronTract''.');
    end
end

% Check if using run directory organization
use_run_dir = ~isempty(fieldnames(run_info));

% Add necessary paths
addpath('src/nim_tractography');
addpath('src/nim_utils');
addpath('src/nim_plots');
addpath('src/nim_challenges');
addpath('src/nim_calculation');

fprintf('=== HINEC Tractography Pipeline ===\n');

% THE PIPELINE, IN ORDER. Everything that depends on config.tractography happens
% here, never in main.m: the nim on disk is the DATASET and nothing else.
%
%   1  load nim     the dataset (img, evec/eval, FA, masks, parcellation, roi_masks)
%   2  field        nim_field         dti | csd   (csd cached to <nim>_csd_<settings>.mat)
%   3  seeds        where streamlines start: roi | brain mask | parcellation | FA
%   4  track        hinec (RK on the interpolated field) | mmf (moving frames, exponential step) | stitching | standard (FACT)
%   5  select       nim_filter_tracks_roi (selection only), nim_resample_track_arc
%   6  save         tracks + options + track_meta, and the IronTract submission

%% Step 1 - load nim (the dataset)
fprintf('Loading data from %s...\n', data_path);
if ~exist(data_path, 'file')
    error('Data file not found: %s', data_path);
end
load(data_path, 'nim');

% Required dataset fields
if ~isfield(nim, 'evec')
    error('Eigenvectors not found. Please run main() first to generate DTI data.');
end
if ~isfield(nim, 'FA')
    error('FA not found. Please run main() first to generate DTI data.');
end

% The voxels of the mask that the tensor fit left at zero get their least-squares
% tensor (preprocessing.refit_zeroed_tensors, default true; see nim_dt_refit_zeroed):
% main does it to the nims it makes, and this reaches a dataset made before, in
% memory (the file is not rewritten). A nim without holes is left as it is. The key
% read here is the one of the tracking config; a call without a config always refits.
if ~use_config || ~isfield(config, 'preprocessing') || ...
        ~isfield(config.preprocessing, 'refit_zeroed_tensors') || config.preprocessing.refit_zeroed_tensors
    nim = nim_dt_refit_zeroed(nim);
end

% A tractography-only run may request bundle masks that were not baked into
% the reusable dataset nim. Attach them here so seeding and ROI filters
% resolve the same named masks without rerunning preprocessing.
if use_config && isfield(config, 'preprocessing') && ...
        isfield(config.preprocessing, 'bundle_roi_dir') && ...
        ~isempty(config.preprocessing.bundle_roi_dir)
    roi_root = char(config.preprocessing.bundle_roi_dir);
    already_attached = isfield(nim, 'roi_source') && ...
        strcmp(char(nim.roi_source), roi_root) && ...
        isfield(nim, 'roi_masks') && isa(nim.roi_masks, 'containers.Map');
    if ~already_attached
        refs = {};
        [data_dir, data_name] = fileparts(data_path);
        refs{end+1} = fullfile(data_dir, [data_name '.nii.gz']); %#ok<AGROW>
        refs{end+1} = fullfile(data_dir, [data_name '_dwi_ref.nii.gz']); %#ok<AGROW>
        if use_run_dir && isfield(run_info, 'intermediate_dir')
            found = dir(fullfile(run_info.intermediate_dir, '*.nii.gz'));
            for ii = 1:numel(found)
                refs{end+1} = fullfile(found(ii).folder, found(ii).name); %#ok<AGROW>
            end
        end
        ref_nii = '';
        for ii = 1:numel(refs)
            if isfile(refs{ii}), ref_nii = refs{ii}; break; end
        end
        if isempty(ref_nii)
            error('runTractography:bundleRoiReference', ...
                'bundle_roi_dir requires a DWI reference NIfTI beside the nim or in the run intermediate directory.');
        end
        fprintf('\n=== Attaching bundle ROIs for this tractography run ===\n');
        nim = nim_attach_bundle_rois(nim, roi_root, ref_nii);
    end
end

%% Tractography options for THIS run (config -> the flat names the trackers take)
if use_config
    fprintf('Loading tractography parameters from YAML config...\n');
    % The config is the canonical nested schema; nim_config_to_options is the
    % single place the legacy flat option names are produced for the trackers.
    options = nim_config_to_options(config);

    % Display key parameters
    fprintf('  Algorithm: %s\n', algorithm);
    fprintf('  Integrator: %s\n', config.tractography.integrator.method);
    fprintf('  Step size: %.4g voxels\n', options.step_size);
    fprintf('  Max arc length: %g voxels (max_steps = %d, derived)\n', ...
        options.max_arc, options.max_steps);
    fprintf('  Seed density: %d seeds/voxel\n', options.seed_density);
    fprintf('  Termination FA: %.2f\n', options.termination_fa);
    fprintf('  Angle threshold: %.1f deg\n', options.angle_thresh);

    if options.adaptive_step
        fprintf('  RKF45 adaptive: enabled (tol=%.4g)\n', options.rkf_tolerance);
    end
else
    fprintf('Setting up default tractography parameters...\n');
    % Use hardcoded defaults (legacy behavior)
    options = struct();
    options.seed_density = 4;
    options.step_size = 0.5;
    options.fa_threshold = 0.15;
    options.termination_fa = 0.15;
    options.angle_thresh = 35;
    options.max_steps = 1000;
    options.max_arc = options.max_steps * options.step_size;   % the trackers stop on arc length
    options.min_length = 35;
    options.order = 1;
    options.interp_method = 'none';
end

%% Step 1b - per-scan FA stop threshold (tractography.termination.fa_mode = percentile)
% Tracker-agnostic: every tracker reads options.termination_fa, so resolving it here
% applies to all of them. The configured absolute value is kept for the record.
if isfield(options, 'termination_fa_mode') && strcmpi(options.termination_fa_mode, 'percentile')
    fa_all = real(double(nim.FA(:)));
    in_brain = isfinite(fa_all);
    if isfield(nim, 'mask') && ~isempty(nim.mask)
        in_brain = in_brain & logical(nim.mask(:));
    end
    options.termination_fa_config = options.termination_fa;
    options.termination_fa = prctile(fa_all(in_brain), options.termination_fa_percentile);
    fprintf('  Termination FA (per scan): %.4f = %gth percentile of in-mask FA (fa_min %.2f ignored)\n', ...
        options.termination_fa, options.termination_fa_percentile, options.termination_fa_config);
end

%% Step 2 - field: the direction model this run tracks on (dti | csd)
% Per-run, never baked into the nim. nim_field owns the sidecar cache (<nim>_csd_<settings>.mat)
% and the rule for when a field is worth caching at all; see its header.
fprintf('\n=== Direction field ===\n');
nim = nim_field(nim, options, data_path);

%% Step 3 - seeds: where streamlines start
% All seeding decisions happen here - nim_tractography_standard.m only executes
fprintf('\n=== Configuring Seeding Strategy ===\n');

% Strategy priority (best to worst):
% 1. Preprocessed brain mask (nim.mask) - most accurate
% 2. Expanded parcellation mask - good for labeled regions
% 3. FA-threshold fallback - basic but works everywhere

seed_mask = [];
seeding_strategy = '';

% Seed FA threshold: voxels below this FA are excluded from seeding.
% Default 0.05 (just excludes CSF). Set seed_fa_threshold: 0.2 in the config
% to seed only from white matter (matched WM-seeding comparisons).
if isfield(options, 'seed_fa_threshold') && ~isempty(options.seed_fa_threshold)
    seed_fa_thr = options.seed_fa_threshold;
else
    seed_fa_thr = 0.05;
end

% Strategy 0: explicit ROI (highest priority). When seeding.roi is set, seeds go
% only in those atlas regions - the cheapest way to interrogate one bundle, and
% the basis of the convergence ladder's fixed seed set.
if isfield(options, 'seed_mask_file') && ~isempty(options.seed_mask_file)
    % seeding.mask_file (2026-12-26): seeds only in the nonzero voxels of a given volume on the
    % dataset grid, constrained to the brain and FA as the other strategies.
    fprintf('Strategy: seed mask file %s\n', options.seed_mask_file);
    seeding_strategy = 'mask_file';
    f = options.seed_mask_file;
    if ~isfile(f), error('runTractography:seedMaskFile', 'seeding.mask_file ''%s'' does not exist.', f); end
    if endsWith(lower(f), '.mat')
        Sm = load(f); fn = fieldnames(Sm);
        if isfield(Sm, 'seed_mask'), M = Sm.seed_mask; elseif numel(fn) == 1, M = Sm.(fn{1});
        else, error('runTractography:seedMaskFile', '%s holds no variable seed_mask.', f); end
    else
        M = niftiread(f);
    end
    if ~isequal(size(M), size(nim.FA))
        error('runTractography:seedMaskFile', 'seeding.mask_file %s is %s, the dataset grid %s.', f, mat2str(size(M)), mat2str(size(nim.FA)));
    end
    M = double(M) ~= 0 & isfinite(double(M));
    fprintf('  %d voxels in the file\n', nnz(M));
    if isfield(nim, 'mask') && ~isempty(nim.mask) && any(nim.mask(:) > 0), M = M & (nim.mask > 0.5); end
    M = M & (nim.FA > seed_fa_thr);
    fprintf('  in the brain with FA > %.2f: %d voxels\n', seed_fa_thr, nnz(M));
    if ~any(M(:)), error('runTractography:emptySeedMaskFile', 'The seed mask of %s is empty after the brain and FA masks.', f); end
    seed_mask = M;

elseif isfield(options, 'seed_roi') && ~isempty(options.seed_roi)
    fprintf('Strategy: explicit ROI seeding\n');
    seeding_strategy = 'roi';

    dil = 0;
    if isfield(options, 'seed_roi_dilate') && ~isempty(options.seed_roi_dilate)
        dil = options.seed_roi_dilate;
    end
    [roi_mask, roi_info] = nim_roi_mask(nim, options.seed_roi, dil);

    % Constrain to brain and FA exactly as the other strategies do, so switching
    % to ROI seeding changes WHERE seeds go and nothing else.
    if isfield(nim, 'mask') && ~isempty(nim.mask) && any(nim.mask(:) > 0)
        roi_mask = roi_mask & (nim.mask > 0.5);
        fprintf('  Intersected with brain mask: %d voxels\n', sum(roi_mask(:)));
    end
    n_before_fa = sum(roi_mask(:));
    roi_mask = roi_mask & (nim.FA > seed_fa_thr);
    fprintf('  FA > %.2f: %d -> %d voxels\n', seed_fa_thr, n_before_fa, sum(roi_mask(:)));

    if ~any(roi_mask(:))
        error('runTractography:emptyRoiSeedMask', ...
            ['ROI seed mask is empty after masking. Voxels: %d raw -> %d dilated -> ' ...
             '%d in brain -> 0 after FA > %.2f. Try a larger seeding.roi_dilate, a ' ...
             'lower seeding.fa_min, or check the region names.'], ...
            roi_info.raw_voxels, roi_info.dilated_voxels, n_before_fa, seed_fa_thr);
    end

    seed_mask = roi_mask;
    options.seed_roi_info = roi_info;

% Strategy 1: Preprocessed brain mask (BEST)
elseif isfield(nim, 'mask') && ~isempty(nim.mask) && any(nim.mask(:) > 0)
    brain_mask = nim.mask > 0.5;
    fprintf('Strategy: Preprocessed brain mask\n');
    seeding_strategy = 'brain_mask';

    % Refine with FA threshold to exclude CSF (and optionally GM if WM-seeding)
    brain_mask = brain_mask & (nim.FA > seed_fa_thr);
    fprintf('  Refined with FA > %.2f for seeding\n', seed_fa_thr);

    seed_mask = brain_mask;

% Strategy 2: Expanded parcellation mask
elseif isfield(nim, 'parcellation_mask') && any(nim.parcellation_mask(:) > 0)
    fprintf('Strategy: Expanded parcellation mask\n');
    parcel_mask = nim.parcellation_mask > 0;

    % Aggressive expansion to capture surrounding white matter
    se = strel('sphere', 3);  % 3-voxel dilation for better coverage
    brain_mask = imdilate(parcel_mask, se);

    % Constrain to reasonable FA to avoid CSF (very low threshold)
    brain_mask = brain_mask & (nim.FA > 0.05);
    fprintf('  Dilated parcellation by 3 voxels\n');
    fprintf('  Constrained with FA > 0.05\n');

    seeding_strategy = 'expanded_parcellation';
    seed_mask = brain_mask;

% Strategy 3: FA-based fallback (CONSERVATIVE)
else
    fprintf('⚠ Strategy: FA-threshold fallback (no brain mask available)\n');
    % Use low FA threshold for better coverage
    brain_mask = nim.FA > 0.10;  % Lower threshold = more coverage
    fprintf('  Using FA > 0.10 for brain boundary\n');
    fprintf('  WARNING: This misses low-anisotropy regions (fornix, cingulum)\n');

    seeding_strategy = 'fa_threshold';
    seed_mask = brain_mask;
end

% Confidence floor (seeding.cl_min): seed only where the voxel tensor is linear,
% not in crossings fitted as one pancake tensor. Applies to every strategy.
if isfield(options, 'seed_cl_min') && ~isempty(options.seed_cl_min) && options.seed_cl_min > 0
    n_before_cl = sum(seed_mask(:));
    seed_mask = seed_mask & nim_seed_cl_mask(nim, options.seed_cl_min);
    fprintf('  CL > %.2f: %d -> %d voxels\n', options.seed_cl_min, n_before_cl, sum(seed_mask(:)));
end
% Coherence floor (seeding.coherence_min): seed only where the principal direction
% agrees with its 3 x 3 x 3 neighbours.
if isfield(options, 'seed_coherence_min') && ~isempty(options.seed_coherence_min) && options.seed_coherence_min > 0
    n_before_coh = sum(seed_mask(:));
    seed_mask = seed_mask & nim_seed_coherence_mask(nim, options.seed_coherence_min);
    fprintf('  coherence > %.2f: %d -> %d voxels\n', options.seed_coherence_min, n_before_coh, sum(seed_mask(:)));
end

% Quality check
seed_voxel_count = sum(seed_mask(:));
if seed_voxel_count == 0
    error('Seed mask is empty! Cannot proceed with tractography.');
end

fprintf('\n✓ Seeding strategy: %s\n', seeding_strategy);
fprintf('✓ Seed voxels: %d (%.1f%% of volume)\n', ...
    seed_voxel_count, 100 * seed_voxel_count / numel(nim.FA));
options.seed_mask = seed_mask;

%% Step 3b - ACT masks (WM/GM/CSF). Not seeding: the other nim-derived input the
% tracker takes, used for the termination half of ACT. Kept here so the seeding
% statistics printed below report the final numbers.
% ACT Configuration: Add tissue masks if available
fprintf('\n=== Anatomically Constrained Tractography (ACT) Configuration ===\n');
act_enabled = ~isfield(options,'act_enabled') || ~isequal(options.act_enabled, 0) && ~isequal(options.act_enabled, false);
if act_enabled && isfield(nim, 'wm_mask') && isfield(nim, 'gm_mask') && isfield(nim, 'csf_mask')
    % All three tissue masks are available - enable full ACT
    options.wm_mask = nim.wm_mask;
    options.gm_mask = nim.gm_mask;
    options.csf_mask = nim.csf_mask;

    wm_voxels = sum(nim.wm_mask(:) > 0.5);
    gm_voxels = sum(nim.gm_mask(:) > 0.5);
    csf_voxels = sum(nim.csf_mask(:) > 0.5);

    fprintf('✓ ACT enabled with tissue segmentation masks:\n');
    fprintf('  WM mask:  %d voxels (%.1f%% of volume)\n', ...
            wm_voxels, 100 * wm_voxels / numel(nim.FA));
    fprintf('  GM mask:  %d voxels (%.1f%% of volume)\n', ...
            gm_voxels, 100 * gm_voxels / numel(nim.FA));
    fprintf('  CSF mask: %d voxels (%.1f%% of volume)\n', ...
            csf_voxels, 100 * csf_voxels / numel(nim.FA));
    % Only the termination half of ACT is implemented: check_tissue_type stops a
    % streamline at GM (kept) or CSF (discarded). Nothing intersects the seed mask
    % with wm_mask, so seeding is NOT WM-constrained - say so rather than claiming it.
    fprintf('  ACT will terminate at GM (valid) and CSF (discarded) boundaries\n');
    fprintf('  Note: seeding is NOT constrained to WM; that half of ACT is not implemented\n');
else
    % ACT off. Hand the tracker empty masks either way - it decides whether ACT
    % is active purely from whether it received them - but say WHICH of the two
    % reasons applies, because the remedies are different and telling someone to
    % regenerate masks they already have sends them in a circle.
    options.wm_mask = [];
    options.gm_mask = [];
    options.csf_mask = [];

    have_masks = isfield(nim, 'wm_mask') && isfield(nim, 'gm_mask') && isfield(nim, 'csf_mask');
    if have_masks
        fprintf('⚠ ACT disabled by config (tractography.act: false)\n');
        fprintf('  Tissue masks ARE present in the nim (WM %d, GM %d, CSF %d voxels)\n', ...
            sum(nim.wm_mask(:) > 0.5), sum(nim.gm_mask(:) > 0.5), sum(nim.csf_mask(:) > 0.5));
        fprintf('  Tractography will use FA-based termination only\n');
        fprintf('  To enable ACT, set  act: true  under tractography: in the config\n');
    else
        fprintf('⚠ ACT disabled: tissue masks not present in the nim\n');
        fprintf('  Tractography will use FA-based termination only\n');
        fprintf('  To enable ACT, run main() to generate tissue masks first\n');
    end
end

% Show detailed seeding statistics
total_seed_locations = sum(seed_mask(:));
estimated_seeds = total_seed_locations * options.seed_density;
fprintf('\n=== Seeding Statistics ===\n');
fprintf('Seed voxels: %d (%.1f%% of volume)\n', ...
    total_seed_locations, 100 * total_seed_locations / numel(nim.FA));
fprintf('Seeds per voxel: %d (density parameter)\n', options.seed_density);
fprintf('Estimated total seeds: %d\n', estimated_seeds);
fprintf('Expected tracks: ~%d (bidirectional from each seed)\n', estimated_seeds * 2);
fprintf('==========================\n');

%% Step 4 - track: integrate the streamlines (algorithm-dependent)
% Generate timestamp for output filename
timestamp = datestr(now, 'yyyy-mm-dd_HH_MM_SS');

% Log the hand-off. Everything the tracker will receive - every nim field and
% every option, with size, origin and meaning - goes to the log and to
% tractography/tracker_input.txt, so a new tracker can be written against what
% a run actually passes rather than against a description of it. The contract
% is documented in docs/TRACKER_INTERFACE.md.
if use_run_dir
    tracker_input_file = fullfile(run_info.tractography_dir, 'tracker_input.txt');
else
    tracker_input_file = '';
end
nim_describe_tracker_input(nim, options, algorithm, tracker_input_file);

track_meta = struct();   % populated by hinec, mmf, stitching and template; empty for standard
if strcmpi(algorithm, 'mmf')
    fprintf('Running moving frames tractography (advanceFrame: frame transport by the connection, exponential step)...\n');
    tic;
    [tracks, track_meta] = nim_tractography_mmf(nim, options);
    elapsed_time = toc;
    output_filename = sprintf('tracks_mmf_%s.mat', timestamp);
elseif strcmpi(algorithm, 'hinec')
    fprintf('Running HINEC high-order tractography (interpolation + RK4 + ACT)...\n');
    tic;
    [tracks, track_meta] = nim_tractography_hinec(nim, options);
    elapsed_time = toc;
    output_filename = sprintf('tracks_hinec_%s.mat', timestamp);
elseif strcmpi(algorithm, 'stitching')
    fprintf('Running short-tractlet stitching...\n');
    tic;
    [tracks, track_meta] = nim_tractography_stitching(nim, options);
    elapsed_time = toc;
    output_filename = sprintf('tracks_stitching_%s.mat', timestamp);
elseif strcmpi(algorithm, 'template')
    % The worked example of the tracker interface. A new algorithm is added by
    % copying nim_tractography_template.m and adding one branch here - see
    % docs/TRACKER_INTERFACE.md.
    fprintf('Running the template tracker (Euler on the interpolated principal eigenvector)...\n');
    tic;
    [tracks, track_meta] = nim_tractography_template(nim, options);
    elapsed_time = toc;
    output_filename = sprintf('tracks_template_%s.mat', timestamp);
else
    fprintf('Running standard FACT tractography...\n');
    tic;
    tracks = nim_tractography_standard(nim, options);
    elapsed_time = toc;
    output_filename = sprintf('tracks_standard_%s.mat', timestamp);
end

fprintf('Tractography completed in %.1f seconds\n', elapsed_time);
fprintf('Generated %d tracks\n', length(tracks));

% Check the tracker honoured the output contract before anything downstream
% trusts it. A tracker that returns the wrong shape fails here, with the rule
% it broke, rather than somewhere inside the ROI filter or the TRK converter.
nim_check_tracker_output(tracks, track_meta);

if isempty(tracks)
    error('No tracks generated! Check FA threshold and seed mask.');
end

%% Step 5 - ROI selection and decimate
% ROI selection (include / exclude waypoints, endpoint pair, containment,
% length). No-op unless a filter.* key is set.
%
% Selection does NOT change what is saved as the tractogram. tracks.mat always
% holds everything the tracker produced, so the scorer sees the unselected run
% and the yield (how many failed each criterion) stays in the data. The
% selection is written beside it as roi_selection.mat (step 6).
[~, roi_filter_stats] = nim_filter_tracks_roi(tracks, nim, options);
if roi_filter_stats.applied && ~any(roi_filter_stats.keep)
    error('runTractography:emptyAfterRoiFilter', ...
        ['ROI selection matched none of the %d tracks. Loosen filter.include_roi, raise ' ...
         'filter.roi_filter_dilate, or check the region names.'], roi_filter_stats.n_in);
end

% Output decimation. Applied AFTER ROI selection, because selection tests which
% voxels a track visits and needs the full-resolution polyline to do that; a
% decimated track could skip a voxel it actually passed through.
if isfield(options, 'output_arc_step') && ~isempty(options.output_arc_step) ...
        && options.output_arc_step > 0
    pts_before = sum(cellfun(@(x) size(x, 1), tracks));
    tracks = nim_resample_track_arc(tracks, options.output_arc_step);
    pts_after = sum(cellfun(@(x) size(x, 1), tracks));
    fprintf('\nOutput decimation: arc_step %.4g voxels, %d -> %d points (%.1f%% of original)\n', ...
        options.output_arc_step, pts_before, pts_after, 100 * pts_after / max(pts_before, 1));
end

%% Step 6 - save
% Statistics first, so the diagnostics file and the log agree.
track_lengths = cellfun(@(x) size(x, 1), tracks);
fprintf('\nTrack Statistics:\n');
fprintf('  Mean length: %.1f points\n', mean(track_lengths));
fprintf('  Max length: %d points\n', max(track_lengths));
fprintf('  Min length: %d points\n', min(track_lengths));

if use_run_dir
    output_dir = run_info.tractography_dir;
    fprintf('\nUsing run directory for tractography output\n');
else
    output_dir = 'tractography_results';
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end
end

save(fullfile(output_dir, output_filename), 'tracks', 'options', 'elapsed_time', 'algorithm', 'track_meta', '-v7.3');
fprintf('\nResults saved to %s/%s\n', output_dir, output_filename);
fprintf('Algorithm used: %s\n', algorithm);

% ROI selection, beside the full tractogram. The file name deliberately does
% not match tracks*.mat, which is what run_ismrm_scoring.sh converts - the
% selection is never what gets scored.
if roi_filter_stats.applied
    roi_selection = struct();
    roi_selection.keep   = roi_filter_stats.keep(:);
    roi_selection.tracks = tracks(roi_filter_stats.keep);
    roi_selection.stats  = rmfield(roi_filter_stats, 'keep');
    roi_selection.track_meta = track_meta;
    if isfield(track_meta, 'seed_index')
        roi_selection.track_meta.seed_index  = track_meta.seed_index(roi_filter_stats.keep);
        roi_selection.track_meta.seed_points = track_meta.seed_points(roi_filter_stats.keep, :);
    end
    % track_meta.trace is indexed by SEED and is left whole: it records what the
    % tracker did for the tracks selection rejected, which are the ones worth
    % diagnosing.
    save(fullfile(output_dir, 'roi_selection.mat'), 'roi_selection', '-v7.3');
    fprintf('ROI selection saved to %s/roi_selection.mat (%d of %d tracks)\n', ...
        output_dir, roi_filter_stats.n_out, roi_filter_stats.n_in);
end

% Save diagnostic information if using run directory
if use_run_dir
    diagnostics_file = fullfile(run_info.diagnostics_dir, 'track_statistics.txt');
    fid = fopen(diagnostics_file, 'w');
    fprintf(fid, 'HINEC Tractography Statistics\n');
    fprintf(fid, '==============================\n\n');
    fprintf(fid, 'Run ID: %s\n', run_info.run_id);
    fprintf(fid, 'Timestamp: %s\n', timestamp);
    fprintf(fid, 'Algorithm: %s\n\n', algorithm);
    fprintf(fid, 'Track Statistics:\n');
    fprintf(fid, '  Total tracks: %d\n', length(tracks));
    if roi_filter_stats.applied
        fprintf(fid, '  ROI selection: %d kept of %d (see roi_selection.mat)\n', ...
            roi_filter_stats.n_out, roi_filter_stats.n_in);
    end
    fprintf(fid, '  Mean length: %.1f points\n', mean(track_lengths));
    fprintf(fid, '  Max length: %d points\n', max(track_lengths));
    fprintf(fid, '  Min length: %d points\n', min(track_lengths));
    fprintf(fid, '  Computation time: %.1f seconds\n', elapsed_time);
    fprintf(fid, '\nSeeding Statistics:\n');
    fprintf(fid, '  Seed voxels: %d\n', total_seed_locations);
    fprintf(fid, '  Seeds per voxel: %d\n', options.seed_density);
    fprintf(fid, '  Estimated total seeds: %d\n', estimated_seeds);
    fclose(fid);
    fprintf('Diagnostics saved to %s\n', diagnostics_file);
end

% IronTract Challenge submission packaging (part of step 6; no-op unless enabled)
if enable_irontract
    fprintf('\n=== IronTract Challenge Submission ===\n');
    fprintf('Generating submission files...\n');

    % Set up IronTract options
    irontract_opts = struct();
    irontract_opts.angle_thresholds = [30, 45, 60, 75, 90];
    % DON'T pass tracks_file - force regeneration with injection site seeds
    irontract_opts.tracks_file = '';  % Empty = regenerate with injection-site seeding
    irontract_opts.base_options = options;

    % NOTE: IronTract has special seeding requirements
    % nim_irontract_submit.m will MODIFY the seed_mask to include injection site
    % This is handled internally by adding: seed_mask | injection_mask
    % See nim_challenges/nim_irontract_submit.m lines 102-128 for details

    % Generate submission files
    nim_irontract_submit(data_path, injection_file, irontract_output_dir, irontract_opts);

    fprintf('IronTract submissions ready in %s/\n', irontract_output_dir);
end

fprintf('=== Tractography Complete ===\n');
end

function val = get_opt(s, field, default)
% Safe struct field accessor with a default.
if isfield(s, field) && ~isempty(s.(field))
    val = s.(field);
else
    val = default;
end
end
