classdef TestPlanarField < matlab.unittest.TestCase
% tractography.planar (2026-12-01): tracking in a plane. Step 2 (nim_field) takes the
% component along the normal of the plane out of the principal eigenvector of every
% voxel and brings it back to unit length; every tracker reads nim.evec(:,:,:,:,1), so
% a tract keeps the coordinate of its seed along that axis. For a flat phantom, where
% that component is noise: FiberCup is three slices of tissue between two empty ones,
% and 38 to 58% of its tracts left the tissue through its top or bottom before they
% reached an end region (runs of 2026-11-27/30).
%
% Pinned here: what the switch does to the field (the component is gone, the in-plane
% direction and everything else are as they were), what it refuses, that the key comes
% through the config (and is on in config/fibercup.yml), and that the RK4 tracker and
% the moving-frame tracker, with and without the hold scheme, keep the height of the
% seed on a slab whose fibres tilt out of the plane.

    properties
        Root
    end

    methods (TestMethodSetup)
        function setup(tc)
            here = fileparts(mfilename('fullpath'));
            tc.Root = fileparts(fileparts(here));
            addpath(genpath(tc.Root));
        end
    end

    methods
        function nim = slab(~, tilt)
            % Three slices of tissue (2 to 4) between two empty ones, as FiberCup is laid
            % out: fibres along x, tilted out of the plane by tilt(i, j, k) degrees.
            d = [40 16 5];
            [I, J, K] = ndgrid(1:d(1), 1:d(2), 1:d(3));
            t = tilt(I, J, K);
            in = false(d); in(:, :, 2:4) = true;
            evec = zeros([d 3 3]);
            evec(:, :, :, 1, 1) = cosd(t);  evec(:, :, :, 3, 1) = sind(t);
            evec(:, :, :, 2, 2) = 1;
            evec(:, :, :, 1, 3) = -sind(t); evec(:, :, :, 3, 3) = cosd(t);
            evec(~repmat(in, [1 1 1 3 3])) = 0;
            ev = repmat(reshape([3 1 1], 1, 1, 1, 3), d); ev(~repmat(in, [1 1 1 3])) = 0;
            nim = struct('FA', double(in), 'mask', in, 'evec', evec, 'eval', ev);
        end
        function o = mmfOpts(tc, seed, hold)
            % The options of TestMmfTracker: the fixture mmf_dti_4a.yml (MMF-4a), and with
            % hold the scheme of config/mmf_dti_march.yml on top of it (MMF-4s).
            cfg = load_config_yaml(fullfile(tc.Root, 'tests', 'fixtures', 'mmf_dti_4a.yml'));
            o = nim_config_to_options(cfg);
            o.seed_mask = seed; o.wm_mask = []; o.gm_mask = []; o.csf_mask = [];
            o.step_size = 0.25; o.max_arc = 60; o.max_steps = 240; o.min_length = 0; o.seed_density = 1;
            if ~strcmp(hold, 'none')
                o.mmf_connection = 'nodal'; o.mmf_hold = hold; o.mmf_reanchor_tol = 0.2;
            end
        end
        function o = rk4Opts(~, seed)
            % The option struct of TestIntegratorOrder: RK4 on the cubic kernel.
            o = struct('seed_mask', seed, 'seed_density', 1, 'seed_strategy', "uniform", ...
                'step_size', 0.25, 'angle_thresh', 0, 'integration_order', 4, ...
                'interp_method', "cubic", 'termination_fa', 0.5, 'seed_fa_threshold', 0.5, ...
                'min_length', 0, 'max_steps', 400, 'enable_diagnostics', false, ...
                'act_enabled', false, 'wm_mask', [], 'gm_mask', [], 'csf_mask', []);
        end
        function T = track(~, scheme, nim, o) %#ok<INUSD>
            if strcmp(scheme, 'RK4')
                evalc('T = nim_tractography_hinec(nim, o);');
            else
                evalc('T = nim_tractography_mmf(nim, o);');
            end
        end
    end

    methods (Test)
        function withoutAPlaneNothingChanges(tc)
            nim = tc.slab(@(i, j, k) 15 + 10 * sin(1.3 * i + 2.1 * j + 0.7 * k));
            evalc('a = nim_field(nim, struct(), '''');');
            tc.verifyEqual(a, nim, 'no key');
            evalc('b = nim_field(nim, struct(''planar'', ''none''), '''');');
            tc.verifyEqual(b, nim, 'planar none');
        end

        function theComponentAlongTheNormalIsRemoved(tc)
            % Unit vectors with every component well away from zero. For each plane the
            % component along its normal is exactly zero afterwards, the length is 1 and
            % the in-plane direction is the one the voxel had; the other eigenvectors, the
            % eigenvalues, FA and the mask are untouched.
            d = [6 5 4];
            [I, J, K] = ndgrid(1:d(1), 1:d(2), 1:d(3));
            v = cat(4, 1 + 0.3 * sin(I + 2 * J), 0.7 + 0.2 * cos(J + 3 * K), 0.5 + 0.4 * sin(2 * I + K));
            v = v ./ sqrt(sum(v .^ 2, 4));
            nim = struct('FA', ones(d), 'mask', true(d), 'evec', zeros([d 3 3]), ...
                         'eval', repmat(reshape([3 2 1], 1, 1, 1, 3), d));
            nim.evec(:, :, :, :, 1) = v; nim.evec(:, :, :, 2, 2) = 1; nim.evec(:, :, :, 3, 3) = 1;
            planes = {'yz', 'xz', 'xy'};                         % the normal is voxel axis 1, 2, 3
            for k = 1:3
                evalc('out = nim_field(nim, struct(''planar'', planes{k}), '''');');
                w = out.evec(:, :, :, :, 1);
                tc.verifyEqual(w(:, :, :, k), zeros(d), planes{k});
                tc.verifyEqual(sqrt(sum(w .^ 2, 4)), ones(d), 'AbsTol', 1e-12, planes{k});
                p = v; p(:, :, :, k) = 0; p = p ./ sqrt(sum(p .^ 2, 4));
                tc.verifyEqual(w, p, 'AbsTol', 1e-12, [planes{k} ': the in-plane direction is unchanged']);
                tc.verifyEqual(out.evec(:, :, :, :, 2:3), nim.evec(:, :, :, :, 2:3), planes{k});
                tc.verifyEqual(out.eval, nim.eval, planes{k});
                tc.verifyEqual(out.FA, nim.FA, planes{k});
                tc.verifyEqual(out.mask, nim.mask, planes{k});
            end
        end

        function anAxisAlongTheNormalTakesTheSecondEigenvector(tc)
            % A principal axis along the normal has no in-plane part: the in-plane part of
            % the second eigenvector, the larger in-plane diffusivity, takes its place.
            d = [3 3 3];
            nim = struct('FA', ones(d), 'mask', true(d), 'evec', zeros([d 3 3]), ...
                         'eval', repmat(reshape([3 2 1], 1, 1, 1, 3), d));
            nim.evec(:, :, :, 1, 1) = 1; nim.evec(:, :, :, 2, 2) = 1; nim.evec(:, :, :, 3, 3) = 1;
            nim.evec(2, 2, 2, :, 1) = [0 0 1]; nim.evec(2, 2, 2, :, 2) = [0.6 0.8 0]; nim.evec(2, 2, 2, :, 3) = [-0.8 0.6 0];
            evalc('out = nim_field(nim, struct(''planar'', ''xy''), '''');');
            tc.verifyEqual(reshape(out.evec(2, 2, 2, :, 1), 1, 3), [0.6 0.8 0], 'AbsTol', 1e-12);
            tc.verifyEqual(reshape(out.evec(1, 1, 1, :, 1), 1, 3), [1 0 0]);
        end

        function voxelsWithoutAnAxisAreLeftAlone(tc)
            % The empty slices stay empty, and a voxel that is not finite stays as it is
            % (the trackers have their own rule for it).
            nim = tc.slab(@(i, j, k) 10 + 0 * i);
            nim.evec(3, 3, 3, :, 1) = NaN;
            evalc('out = nim_field(nim, struct(''planar'', ''xy''), '''');');
            w = out.evec(:, :, :, :, 1);
            tc.verifyEqual(w(:, :, [1 5], :), zeros(40, 16, 2, 3), 'the empty slices stay empty');
            tc.verifyTrue(all(isnan(w(3, 3, 3, :))), 'a voxel that is not finite stays as it is');
            w(3, 3, 3, :) = [1 0 0];
            tc.verifyEqual(w(:, :, 2:4, :), repmat(reshape([1 0 0], 1, 1, 1, 3), [40 16 3 1]), 'AbsTol', 1e-12);
        end

        function aPlaneIsRefusedForTheCsdFieldAndWhenItIsNotOne(tc)
            nim = tc.slab(@(i, j, k) 10 + 0 * i);
            tc.verifyError(@() nim_field(nim, struct('field', 'csd', 'planar', 'xy'), ''), 'nim_field:planarField');
            tc.verifyError(@() nim_field(nim, struct('planar', 'zz'), ''), 'nim_field:planar');
        end

        function theKeyComesThroughTheConfig(tc)
            % The schema default is none, --set planar=xy reaches the flat option that
            % nim_field reads, and config/fibercup.yml tracks in the plane of the phantom.
            w = warning('off', 'all'); cw = onCleanup(@() warning(w)); %#ok<NASGU>
            root = tc.Root; %#ok<NASGU>
            evalc('cfg = load_config_yaml(fullfile(root, ''config'', ''hinec_dti.yml''));');
            o = nim_config_to_options(cfg);
            tc.verifyEqual(char(o.planar), 'none', 'the schema default');
            evalc('cfg = nim_config_apply_overrides(cfg, {''planar=xy''});');
            o = nim_config_to_options(cfg);
            tc.verifyEqual(char(o.planar), 'xy', '--set planar=xy');
            evalc('fc = load_config_yaml(fullfile(root, ''config'', ''fibercup.yml''));');
            of = nim_config_to_options(fc);
            tc.verifyEqual(char(of.planar), 'xy', 'config/fibercup.yml tracks in the plane of the phantom');
            evalc('fc = nim_config_apply_overrides(fc, {''planar=none''});');
            of = nim_config_to_options(fc);
            tc.verifyEqual(char(of.planar), 'none', '--set planar=none gives the three-dimensional tracking back');
        end

        function everySchemeKeepsTheHeightOfItsSeed(tc)
            % The slab with a tilt of 5 to 25 degrees that changes from voxel to voxel.
            % Along +x a tract climbs and along -x it sinks, so without the plane every
            % tract leaves the tissue through its top and its bottom within a few voxels.
            % With planar xy the field is (1, 0, 0): each tract is the line through its
            % seed, at the height of the seed, from one end of the slab to the other, for
            % the RK4 tracker and for the moving-frame tracker without (MMF-4a) and with
            % the hold scheme (MMF-4s).
            nim = tc.slab(@(i, j, k) 15 + 10 * sin(1.3 * i + 2.1 * j + 0.7 * k));
            evalc('flat = nim_field(nim, struct(''planar'', ''xy''), '''');');
            seed = false(size(nim.FA)); seed(20, 8, 2:4) = true;           % one seed at the centre of each slice
            span = @(T, c) cellfun(@(t) max(t(:, c)) - min(t(:, c)), T);
            schemes = {'MMF-4a', 'MMF-4s', 'RK4'};
            for s = 1:numel(schemes)
                switch schemes{s}
                    case 'MMF-4a', o = tc.mmfOpts(seed, 'none');
                    case 'MMF-4s', o = tc.mmfOpts(seed, 'march');
                    otherwise,     o = tc.rk4Opts(seed);
                end
                T0 = tc.track(schemes{s}, nim, o);
                T1 = tc.track(schemes{s}, flat, o);
                tc.assertNotEmpty(T0, schemes{s});
                tc.assertNumElements(T1, 3, schemes{s});
                tc.verifyGreaterThan(max(span(T0, 3)), 0.3, [schemes{s} ': without the plane a tract changes its height']);
                tc.verifyLessThan(max(span(T1, 3)), 1e-9, [schemes{s} ': in the plane a tract keeps the height of its seed']);
                tc.verifyLessThan(max(span(T1, 2)), 1e-9, [schemes{s} ': and follows the in-plane direction, here x']);
                tc.verifyGreaterThan(min(span(T1, 1)), 30, [schemes{s} ': from one end of the slab to the other']);
                z = sort(cellfun(@(t) t(1, 3), T1));
                tc.verifyEqual(reshape(z, 1, 3), [2 3 4], 'AbsTol', 1e-9, [schemes{s} ': one tract at the height of each seed']);
            end
        end
    end
end
