function options = nim_config_to_options(config)
% nim_config_to_options: Canonical nested config -> flat tracker option struct.
%
% This is the ONE place where the legacy flat option names live. Trackers keep
% reading `options.step_size`, `options.integration_order`, etc.; the config
% surface users see is the canonical nested schema. When the trackers are later
% updated to read canonical names, this function shrinks and then disappears.
%
%   options = nim_config_to_options(load_config_yaml('config/ismrm2015.yml'))

    if ~isstruct(config) || ~isfield(config, 'tractography')
        error('nim_config_to_options:badInput', 'Expected a config struct with a tractography section.');
    end
    t = config.tractography;

    options = struct();

    % --- identity -----------------------------------------------------------
    options.algorithm = t.algorithm;
    options.field     = t.field;
    options.planar    = t.planar;      % step 2 (nim_field): none | xy | xz | yz

    % --- integrator ---------------------------------------------------------
    % integration_order is a METHOD selector in the trackers, despite the name.
    switch t.integrator.method
        case 'euler', options.integration_order = 1;
        case 'rk2',   options.integration_order = 2;
        case 'rk4',   options.integration_order = 4;
        case 'rkf45', options.integration_order = 5;
        otherwise
            error('nim_config_to_options:badMethod', 'Unknown integrator.method "%s".', t.integrator.method);
    end
    options.step_size = t.integrator.step;

    % Adaptivity applies only to rkf45. Fixed-step methods must report false,
    % which is exactly what the old configs carried.
    options.adaptive_step = strcmp(t.integrator.method, 'rkf45') && t.integrator.adaptive;

    options.rkf_tolerance = t.integrator.tolerance;
    options.step_min      = t.integrator.step_min;
    options.step_max      = t.integrator.step_max;
    options.rkf_safety    = t.integrator.safety;
    options.integrator    = t.integrator.method;      % stepping scheme name (hinec, stitching)

    % --- interpolation ------------------------------------------------------
    options.interp_method = t.interpolation.method;
    options.upsample      = t.interpolation.upsample;
    % NOTE: no sel_power. It was a direction-steering term, removed from hinec -
    % tracking is interpolation + integration only (see nim_config_retired).

    % --- seeding ------------------------------------------------------------
    options.seed_density       = t.seeding.density;
    options.seed_strategy      = t.seeding.strategy;
    options.seed_fa_threshold  = t.seeding.fa_min;
    options.seed_cl_min        = t.seeding.cl_min;
    options.seed_coherence_min = t.seeding.coherence_min;
    options.seed_roi           = t.seeding.roi;
    options.seed_roi_dilate    = t.seeding.roi_dilate;
    options.seed_mask_file     = t.seeding.mask_file;

    % --- termination --------------------------------------------------------
    options.termination_fa = t.termination.fa_min;
    options.termination_fa_mode       = t.termination.fa_mode;
    options.termination_fa_percentile = t.termination.fa_percentile;
    options.angle_thresh   = t.termination.angle_max;
    options.min_length     = t.termination.min_arc;

    % An angle_max above 90 degrees per step cannot fire. Tangents are sign-aligned
    % because v1 is a line field, so the measured turn lives in [0, 90] and a
    % larger angle_max is not a loose criterion - it is an absent one. Say so, loudly:
    % a silently inert termination criterion looks exactly like a satisfied one,
    % and it is worst at the coarse end of a step-size ladder, where it switches
    % itself off and then back on as the ladder refines.
    if t.termination.angle_max > 0
        [angle_max_deg, ~] = nim_angle_limit(t.termination.angle_max, t.integrator.step);
        if angle_max_deg >= 90 && strcmpi(t.algorithm, 'mmf')
            % The mmf tracker bounds the rotation of a frame step and the turn of the
            % heading as the data see it, neither confined to 90 degrees, so for it the
            % ceiling is a real cap rather than an inert angle_max.
            warning('nim_config:angleMaxCapped', ...
                ['angle_max = %g deg/voxel at step = %g gives a %.1f deg limit per step; the mmf tracker ' ...
                 'caps it at the 90 deg ceiling of nim_angle_limit, so the criterion stays active as ' ...
                 'a 90 deg per step cap (minimum radius of curvature %.2f voxels) instead of the ' ...
                 'configured rate. Use angle_max <= %.0f for the configured rate to apply at this step.'], ...
                t.termination.angle_max, t.integrator.step, ...
                t.termination.angle_max * t.integrator.step, t.integrator.step / (pi/2), ...
                floor(90 / t.integrator.step));
        elseif angle_max_deg >= 90
            warning('nim_config:angleMaxInert', ...
                ['angle_max = %g deg/voxel at step = %g gives a %.1f deg limit per step, which is >= the ' ...
                 '90 deg ceiling: the angle criterion CANNOT fire and is effectively disabled. ' ...
                 'Use angle_max <= %.0f to make it active at this step, or angle_max: 0 to ' ...
                 'disable it deliberately.'], ...
                t.termination.angle_max, t.integrator.step, ...
                t.termination.angle_max * t.integrator.step, floor(90 / t.integrator.step));
        end
    end

    % max_steps is DERIVED from arc length, so refining the step can no longer
    % silently truncate tracks. This is the round-trip inverse of the legacy
    % migration (max_arc = max_steps * step), so existing configs are unchanged.
    options.max_steps = ceil(t.termination.max_arc / t.integrator.step);
    options.max_arc   = t.termination.max_arc;

    % NOTE: fa_threshold is deliberately NOT emitted. It was functionally dead
    % (see nim_config_retired) and every original config set it to 0.1, which is
    % also every tracker's internal default - so omitting it is behaviour-identical.

    % --- filtering ----------------------------------------------------------
    options.include_roi = t.filter.include_roi;
    options.exclude_roi = t.filter.exclude_roi;
    options.roi_filter_mode = t.filter.mode;
    options.roi_filter_dilate = t.filter.roi_dilate;
    options.endpoints_in      = t.filter.endpoints_in;
    options.contained_in      = t.filter.contained_in;
    options.any_in            = t.filter.any_in;
    options.length            = t.filter.length;
    options.length_x          = t.filter.length_x;
    options.length_y          = t.filter.length_y;
    options.length_z          = t.filter.length_z;
    options.length_x_abs      = t.filter.length_x_abs;
    options.length_y_abs      = t.filter.length_y_abs;
    options.length_z_abs      = t.filter.length_z_abs;

    % --- debug ----------------------------------------------------------------
    options.trace     = t.debug.trace;
    options.trace_max = t.debug.trace_max;

    % --- output -------------------------------------------------------------
    options.output_arc_step = t.output.arc_step;

    % --- act / diagnostics --------------------------------------------------
    options.act_enabled        = t.act;
    options.enable_diagnostics = t.diagnostics;

    % --- csd ----------------------------------------------------------------
    options.csd_peaks_file   = t.csd.peaks_file;
    options.csd_lmax         = t.csd.lmax;
    options.csd_max_peaks    = t.csd.max_peaks;
    options.csd_super_resolution = t.csd.super_resolution;
    options.csd_peak_thresh  = t.csd.peak_thresh;
    options.csd_peak_min_sep = t.csd.peak_min_sep;
    options.csd_n_iter       = t.csd.n_iter;

    % --- mmf ----------------------------------------------------------------
    options.mmf_mode           = t.mmf.mode;
    options.mmf_reanchor_tol   = t.mmf.reanchor_tol;
    options.mmf_gradient_delta = t.mmf.gradient_delta;
    options.mmf_connection     = t.mmf.connection;
    options.mmf_max_turn       = t.mmf.max_turn;
    options.mmf_hold           = t.mmf.hold;
    options.mmf_hold_min       = t.mmf.hold_min;
    options.mmf_hold_k         = t.mmf.hold_k;
    options.mmf_hold_guard     = t.mmf.hold_guard;
    options.mmf_coast_max      = t.mmf.coast_max;
    options.mmf_agree_tol      = t.mmf.agree_tol;
    options.mmf_follow         = t.mmf.follow;
    options.mmf_follow_tol     = t.mmf.follow_tol;
    options.mmf_exit_tol       = t.mmf.exit_tol;     % obsolete 2026-11-23: passed on only so that the tracker can warn that it is ignored
    options.mmf_exit_delay     = t.mmf.exit_delay;   % obsolete 2026-11-23: passed on only so that the tracker can warn that it is ignored
    options.mmf_seed_trusted   = t.mmf.seed_trusted;
    options.mmf_seed_grace     = t.mmf.seed_grace;
    options.mmf_seed_follow    = t.mmf.seed_follow;
    options.mmf_seed_peak      = t.mmf.seed_peak;
    options.mmf_seed_highest_peak = t.mmf.seed_highest_peak;
    options.mmf_seed_fill_buffer = t.mmf.seed_fill_buffer;
    options.mmf_coast_pull = t.mmf.coast_pull;
    options.mmf_zone_min_cluster = t.mmf.zone_min_cluster;
    options.mmf_seed_borrow    = t.mmf.seed_borrow;
    options.mmf_mask_stop      = t.mmf.mask_stop;
    options.mmf_fa_stop        = t.mmf.fa_stop;
    options.mmf_fa_ext         = t.mmf.fa_ext;
    options.mmf_fa_ext_min     = t.mmf.fa_ext_min;
    options.mmf_confidence     = t.mmf.confidence;
    options.mmf_peak_ratio     = t.mmf.peak_ratio;
    options.mmf_cp_thresh      = t.mmf.cp_thresh;
    options.mmf_confidence_file = t.mmf.confidence_file;

    % --- stitching ----------------------------------------------------------
    options.stitching       = t.stitching;
end
