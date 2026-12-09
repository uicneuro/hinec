classdef TestConfigSchema < matlab.unittest.TestCase
    % Tests for the Phase 0 config schema rework: parser, migration,
    % validation, CLI overrides, and documentation drift.

    properties
        Root
    end

    methods (TestClassSetup)
        function setup(tc)
            here = fileparts(mfilename('fullpath'));
            tc.Root = fullfile(here, '..', '..');
            addpath(fullfile(tc.Root, 'src', 'nim_utils'));
        end
    end

    methods (Test)

        % ---------------------------------------------------------- schema
        function schemaLoadsAndIsWellFormed(tc)
            S = nim_config_schema();
            tc.verifyGreaterThan(numel(S), 30);
            for i = 1:numel(S)
                tc.verifyNotEmpty(S(i).path);
                tc.verifyTrue(any(strcmp(S(i).type, {'numeric','string','logical','list'})), ...
                    sprintf('%s has an unknown type "%s"', S(i).path, S(i).type));
                tc.verifyNotEmpty(S(i).help, sprintf('%s has no help text', S(i).path));
                n = numel(split(S(i).path, '.'));
                tc.verifyTrue(n == 2 || n == 3, ...
                    sprintf('%s must be section.key or section.group.key', S(i).path));
            end
        end

        function legacyAliasesAreUnique(tc)
            % A duplicated alias would make migration ambiguous.
            S = nim_config_schema();
            all_leg = {};
            for i = 1:numel(S), all_leg = [all_leg, S(i).legacy]; end %#ok<AGROW>
            tc.verifyEqual(numel(unique(all_leg)), numel(all_leg), ...
                'Duplicate legacy alias across schema entries.');
        end

        function retiredKeysAreNotAlsoSchemaKeys(tc)
            S = nim_config_schema(); R = nim_config_retired();
            leaves = {};
            for i = 1:numel(S)
                p = split(S(i).path, '.'); leaves{end+1} = p{end}; %#ok<AGROW>
                leaves = [leaves, S(i).legacy]; %#ok<AGROW>
            end
            for i = 1:numel(R)
                tc.verifyFalse(any(strcmp(leaves, R(i).key)), ...
                    sprintf('"%s" is both retired and live in the schema.', R(i).key));
            end
        end


        function schemaDefaultsMatchTrackerDefaults(tc)
            % Regression guard. The schema now OWNS defaults for keys the old
            % loader never set, where the tracker's own `if ~isfield` default used
            % to apply. If the two disagree, a config that omits the key silently
            % changes behaviour. This caught sel_power (schema said 16, the hinec
            % tracker defaults to 0) - a config omitting it would have flipped from
            % plain interpolation to trajectory-dependent selection.
            S = nim_config_schema();
            expected = { ...
                'tractography.field',                   'dti';  % hinec.m:113
                'tractography.seeding.fa_min',          0.05;   % runTractography.m:162
                'tractography.csd.lmax',                4;      % runTractography.m
                'tractography.csd.n_iter',              50;
                'tractography.csd.peak_thresh',         0.2;
                'tractography.csd.peak_min_sep',        45;
                'tractography.csd.max_peaks',           3};
            for i = 1:size(expected, 1)
                path = expected{i,1}; want = expected{i,2};
                idx = find(strcmp({S.path}, path), 1);
                tc.assertNotEmpty(idx, sprintf('%s missing from schema', path));
                got = S(idx).default;
                if ischar(want)
                    tc.verifyEqual(char(got), want, ...
                        sprintf('%s default must match the tracker default', path));
                else
                    tc.verifyEqual(double(got), want, ...
                        sprintf('%s default must match the tracker default', path));
                end
            end
        end

        function selPowerIsFullyRemovedFromHinec(tc)
            % sel_power was a direction-steering term with no justification for
            % DTI. HINEC is interpolation + integration only; the key is retired
            % and the tracker must not reference it at all.
            S = nim_config_schema();
            tc.verifyEmpty(find(contains({S.path}, 'sel_power'), 1), ...
                'No sel_power-family key may remain in the schema.');
            R = nim_config_retired();
            tc.verifyTrue(any(strcmp({R.key}, 'sel_power')), ...
                'sel_power must be listed as retired.');
            src = fileread(fullfile(tc.Root, 'src', 'nim_tractography', ...
                                    'nim_tractography_hinec.m'));
            tc.verifyFalse(contains(src, 'sel_power'), ...
                'The hinec tracker still references sel_power.');
            tc.verifyFalse(contains(src, 'interp_e1_traj_h'), ...
                'The sel_power DTI interpolation path is still present.');
        end

        function frameSelPowerIsGoneToo(tc)
            % frame_sel_power was the same mechanism as sel_power, living inside
            % the (since removed) mmf geometry: each 3x3x3 neighbour weighted
            % |n.e1|^sel when denoising the tangent field. Old configs must
            % still be told why the key is gone.
            %
            % It was measured against the curvature of the ISMRM ground-truth
            % curves before removal. The exponent changed nothing (correlation
            % 0.217-0.239 across sel 0 to 64) and every setting suppressed
            % curvature roughly 17x below the true 0.1538/vox, because the
            % direction field's own error (8-22 deg) is the size of the turn per
            % voxel being differentiated (8.8 deg).
            S = nim_config_schema();
            tc.verifyEmpty(find(strcmp({S.path}, 'tractography.mmf.frame_sel_power'), 1), ...
                'frame_sel_power must not be in the schema.');
            R = nim_config_retired();
            tc.verifyTrue(any(strcmp({R.key}, 'frame_sel_power')), ...
                'frame_sel_power must be listed as retired so old configs are told why.');
        end

        % ---------------------------------------------------------- parser
        function allShippedConfigsLoad(tc)
            w = warning('off','all'); c = onCleanup(@() warning(w));
            f = dir(fullfile(tc.Root, 'config', '*.yml'));
            tc.verifyGreaterThan(numel(f), 0);
            for i = 1:numel(f)
                cfg = load_config_yaml(fullfile(tc.Root, 'config', f(i).name));
                tc.verifyTrue(isfield(cfg, 'tractography'));
                tc.verifyTrue(isfield(cfg.tractography, 'integrator'));
            end
        end

        function nestingDeeperThanTwoLevelsIsRejected(tc)
            p = [tempname '.yml'];
            fid = fopen(p,'w');
            fprintf(fid, 'tractography:\n  integrator:\n    sub:\n      key: 1\n');
            fclose(fid);
            c = onCleanup(@() delete(p));
            tc.verifyError(@() nim_yaml_parse(p), 'nim_yaml_parse:tooDeep');
        end

        function inlineListsParse(tc)
            p = [tempname '.yml'];
            fid = fopen(p,'w');
            fprintf(fid, 'tractography:\n  seeding:\n    roi: [41, 42, ''Uncinate fasciculus R'']\n');
            fclose(fid);
            c = onCleanup(@() delete(p));
            r = nim_yaml_parse(p);
            tc.verifyEqual(numel(r.tractography.seeding.roi), 3);
            tc.verifyEqual(r.tractography.seeding.roi{1}, 41);
            tc.verifyEqual(r.tractography.seeding.roi{3}, 'Uncinate fasciculus R');
        end

        % ------------------------------------------------------ validation
        function unknownKeyIsRejected(tc)
            p = [tempname '.yml'];
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  nonsense_key: 1\n'); fclose(fid);
            c = onCleanup(@() delete(p));
            tc.verifyError(@() load_config_yaml(p), 'load_config_yaml:unknownKey');
        end

        function adaptiveKeyWithFixedStepMethodIsRejected(tc)
            p = [tempname '.yml'];
            fid = fopen(p,'w');
            fprintf(fid, 'tractography:\n  integrator:\n    method: rk4\n    tolerance: 0.01\n');
            fclose(fid);
            c = onCleanup(@() delete(p));
            tc.verifyError(@() load_config_yaml(p), 'load_config_yaml:adaptiveWithFixedStep');
        end

        function outOfRangeValueIsRejected(tc)
            p = [tempname '.yml'];
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  seeding:\n    density: -3\n'); fclose(fid);
            c = onCleanup(@() delete(p));
            tc.verifyError(@() load_config_yaml(p), 'load_config_yaml:outOfRange');
        end

        function followIsAnOptionOfTheHoldScheme(tc)
            % mmf.follow and mmf.follow_tol (2026-12-03). The defaults do not change the
            % tracker (none; 0.6 rad is read only with follow csd_peaks). The new values
            % load from a config and with --set and reach the flat options; a value
            % outside the list is rejected.
            S = nim_config_schema();
            e = S(strcmp({S.path}, 'tractography.mmf.follow'));
            tc.assertNumElements(e, 1);
            tc.verifyEqual(e.default, 'none');
            e = S(strcmp({S.path}, 'tractography.mmf.follow_tol'));
            tc.assertNumElements(e, 1);
            tc.verifyEqual(e.default, 0.6);
            p = [tempname '.yml'];  c = onCleanup(@() delete(p));
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  algorithm: mmf\n'); fclose(fid);
            cfg = load_config_yaml(p);
            o = nim_config_to_options(cfg);
            tc.verifyEqual(o.mmf_follow, 'none');
            tc.verifyEqual(o.mmf_follow_tol, 0.6);
            c2 = nim_config_apply_overrides(cfg, {'mmf.follow=csd_peaks', 'mmf.follow_tol=0.4'});
            o2 = nim_config_to_options(c2);
            tc.verifyEqual(o2.mmf_follow, 'csd_peaks');
            tc.verifyEqual(o2.mmf_follow_tol, 0.4);
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  algorithm: mmf\n  mmf:\n    follow: csd_peaks\n    follow_tol: 0.4\n'); fclose(fid);
            o3 = nim_config_to_options(load_config_yaml(p));
            tc.verifyEqual(o3.mmf_follow, 'csd_peaks');
            tc.verifyEqual(o3.mmf_follow_tol, 0.4);
            tc.verifyError(@() nim_config_apply_overrides(cfg, {'mmf.follow=fod'}), 'nim_config_apply_overrides:badValue');
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  mmf:\n    follow: fod\n'); fclose(fid);
            tc.verifyError(@() load_config_yaml(p), 'load_config_yaml:badValue');
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  mmf:\n    follow_tol: -1\n'); fclose(fid);
            tc.verifyError(@() load_config_yaml(p), 'load_config_yaml:outOfRange');
        end

        function theFiberCupConfigOfMmf4cIsMmf4sWithTheCsdPeaks(tc)
            % config/fibercup_mmf4s.yml is MMF-4s with the combined zone since
            % 2026-12-09 (confidence cl_csd, peak_ratio 0.5; the zone of the tensor CL
            % from 2026-12-05 until then), and follows nothing.
            % config/fibercup_mmf4c.yml (2026-12-04) is MMF-4c on the FiberCup
            % phantom: fibercup_mmf4s with the zone of the CSD peaks alone and mmf.follow
            % csd_peaks, and nothing else, with the tolerance of 0.6 rad kept on
            % 2026-12-04. Only MMF-4c follows a CSD peak.
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            cs = load_config_yaml(fullfile(tc.Root, 'config', 'fibercup_mmf4s.yml'));
            cc = load_config_yaml(fullfile(tc.Root, 'config', 'fibercup_mmf4c.yml'));
            os = nim_config_to_options(cs);
            oc = nim_config_to_options(cc);
            tc.verifyEqual(os.mmf_confidence, 'cl_csd');
            tc.verifyEqual(os.mmf_peak_ratio, 0.5);
            tc.verifyEqual(os.mmf_follow, 'none');
            tc.verifyEqual(os.mmf_hold, 'march');
            tc.verifyEqual(os.mmf_hold_k, 18);
            tc.verifyEqual(os.mmf_agree_tol, 0.6);
            tc.verifyEqual(oc.mmf_confidence, 'csd_peaks');
            tc.verifyEqual(oc.mmf_follow, 'csd_peaks');
            tc.verifyEqual(oc.mmf_follow_tol, 0.6);
            tc.verifyEqual(oc.mmf_hold, 'march');
            ow = nim_config_to_options(nim_config_apply_overrides(cs, {'mmf.confidence=csd_peaks', 'mmf.follow=csd_peaks'}));
            tc.verifyEqual(oc, ow, 'fibercup_mmf4c must be fibercup_mmf4s with mmf.confidence csd_peaks and mmf.follow csd_peaks.');
        end

        function theDefaultsOfMmfAreMmf4s(tc)
            % MMF-4s: the zone is where the tensor CL is below 0.2 and the CSD has two or
            % more peaks (the combined zone, confidence cl_csd with hold_min 0.2 and
            % peak_ratio 0.5, since 2026-12-09; the tensor CL alone, confidence cl, from
            % 2026-12-04 until then), the buffer holds 18 trusted nodes, a tract coming out
            % of the zone is re-anchored only where the tensor axis lies within 0.6 rad of
            % its heading, and it follows nothing in the zone. These are the schema
            % defaults, so that algorithm: mmf alone and config/mmf_dti_march.yml run
            % MMF-4s. Only MMF-4c follows the CSD peaks.
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            S = nim_config_schema();
            def = @(k) S(strcmp({S.path}, ['tractography.mmf.' k])).default;
            tc.verifyEqual(def('hold'), 'march');
            tc.verifyEqual(def('confidence'), 'cl_csd');
            tc.verifyEqual(def('peak_ratio'), 0.5);
            tc.verifyEqual(def('hold_min'), 0.2);
            tc.verifyEqual(def('hold_k'), 18);
            tc.verifyEqual(def('agree_tol'), 0.6);
            tc.verifyEqual(def('follow'), 'none');
            o = nim_config_to_options(load_config_yaml(fullfile(tc.Root, 'config', 'mmf_dti_march.yml')));
            tc.verifyEqual(o.mmf_hold, 'march');
            tc.verifyEqual(o.mmf_confidence, 'cl_csd');
            tc.verifyEqual(o.mmf_peak_ratio, 0.5);
            tc.verifyEqual(o.mmf_hold_min, 0.2);
            tc.verifyEqual(o.mmf_hold_k, 18);
            tc.verifyEqual(o.mmf_agree_tol, 0.6);
            tc.verifyEqual(o.mmf_follow, 'none');
        end

        function theMmf4cPresetIsMmfDtiMarchWithTheCsdPeaks(tc)
            % config/mmf_dti_mmf4c.yml (2026-12-04) is MMF-4c on brain data: MMF-4s
            % (config/mmf_dti_march.yml) whose zone and whose direction in the zone come
            % from the CSD peaks (confidence csd_peaks with peak_ratio 0.5, follow
            % csd_peaks), and nothing else. The ISMRM 2015 test of 2026-12-04 ran MMF-4c
            % with these options.
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            cm = load_config_yaml(fullfile(tc.Root, 'config', 'mmf_dti_march.yml'));
            cc = load_config_yaml(fullfile(tc.Root, 'config', 'mmf_dti_mmf4c.yml'));
            oc = nim_config_to_options(cc);
            tc.verifyEqual(oc.mmf_hold, 'march');
            tc.verifyEqual(oc.mmf_confidence, 'csd_peaks');
            tc.verifyEqual(oc.mmf_peak_ratio, 0.5);
            tc.verifyEqual(oc.mmf_follow, 'csd_peaks');
            tc.verifyEqual(oc.mmf_follow_tol, 0.6);
            tc.verifyEqual(oc.mmf_hold_k, 18);
            tc.verifyEqual(oc.mmf_agree_tol, 0.6);
            ow = nim_config_to_options(nim_config_apply_overrides(cm, ...
                {'mmf.confidence=csd_peaks', 'mmf.peak_ratio=0.5', 'mmf.follow=csd_peaks'}));
            tc.verifyEqual(oc, ow, 'mmf_dti_mmf4c must be mmf_dti_march with the CSD peaks for the zone and for the direction in it.');
        end

        function infIsANumberOnlyWhereTheRangeAllowsIt(tc)
            % mmf.exit_tol and mmf.coast_max have the range [0, Inf] and the default Inf
            % (no cap; mmf.exit_tol, obsolete since 2026-11-23, is still read so that
            % existing configs load, and the tracker ignores it); inf, Inf and .inf are that number in a config and
            % with --set, and a key with a finite range still rejects it. mmf.agree_tol
            % (2026-12-02) has the same range; its default is 0.6 rad since 2026-12-04
            % (MMF-4s; Inf until then), and Inf, no test, is still a value it takes.
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            S = nim_config_schema();
            for key = {'tractography.mmf.exit_tol', 'tractography.mmf.coast_max', 'tractography.mmf.agree_tol'}   % agree_tol: 2026-12-02
                e = S(strcmp({S.path}, key{1}));
                want = Inf; if strcmp(key{1}, 'tractography.mmf.agree_tol'), want = 0.6; end
                tc.verifyEqual(e.default, want, key{1});
                tc.verifyEqual(e.range, [0 Inf], key{1});
            end
            p = [tempname '.yml'];  c = onCleanup(@() delete(p));
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  algorithm: mmf\n'); fclose(fid);
            cfg = load_config_yaml(p);
            tc.verifyEqual(cfg.tractography.mmf.exit_tol, Inf);
            tc.verifyEqual(cfg.tractography.mmf.coast_max, Inf);
            tc.verifyEqual(cfg.tractography.mmf.agree_tol, 0.6);
            c3 = nim_config_apply_overrides(cfg, {'mmf.agree_tol=0.5'});
            tc.verifyEqual(c3.tractography.mmf.agree_tol, 0.5);
            o3 = nim_config_to_options(c3);
            tc.verifyEqual(o3.mmf_agree_tol, 0.5);
            c4 = nim_config_apply_overrides(cfg, {'mmf.agree_tol=inf'});
            tc.verifyEqual(nim_config_to_options(c4).mmf_agree_tol, Inf);
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  mmf:\n    agree_tol: inf\n'); fclose(fid);
            tc.verifyEqual(load_config_yaml(p).tractography.mmf.agree_tol, Inf);
            words = {'inf', 'Inf', '.inf'};
            for k = 1:numel(words)
                fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  mmf:\n    exit_tol: 0.5\n    coast_max: %s\n', words{k}); fclose(fid);
                ck = load_config_yaml(p);
                tc.verifyEqual(ck.tractography.mmf.coast_max, Inf, words{k});
                tc.verifyEqual(ck.tractography.mmf.exit_tol, 0.5);
                c2 = nim_config_apply_overrides(ck, {['mmf.exit_tol=' words{k}], 'mmf.coast_max=12'});
                tc.verifyEqual(c2.tractography.mmf.exit_tol, Inf, words{k});
                tc.verifyEqual(c2.tractography.mmf.coast_max, 12);
            end
            tc.verifyError(@() nim_config_apply_overrides(cfg, {'mmf.hold_guard=inf'}), 'nim_config_apply_overrides:badType');
            tc.verifyError(@() nim_config_apply_overrides(cfg, {'mmf.exit_tol=-inf'}), 'nim_config_apply_overrides:badType');
            fid = fopen(p,'w'); fprintf(fid, 'tractography:\n  mmf:\n    hold_guard: inf\n'); fclose(fid);
            tc.verifyError(@() load_config_yaml(p), 'load_config_yaml:badType');
        end

        % ------------------------------------------------------- migration
        function legacyIntegrationOrderMigrates(tc)
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            p = [tempname '.yml'];
            fid = fopen(p,'w');
            fprintf(fid, 'tractography:\n  integration_order: 5\n  adaptive_step: true\n  step_size: 0.2\n');
            fclose(fid);
            c = onCleanup(@() delete(p));
            cfg = load_config_yaml(p);
            tc.verifyEqual(cfg.tractography.integrator.method, 'rkf45');
            o = nim_config_to_options(cfg);
            tc.verifyEqual(o.integration_order, 5);
            tc.verifyTrue(o.adaptive_step);
        end

        function maxStepsMigratesToArcLengthAndRoundTrips(tc)
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            p = [tempname '.yml'];
            fid = fopen(p,'w');
            fprintf(fid, 'tractography:\n  step_size: 0.2\n  max_steps: 3000\n');
            fclose(fid);
            c = onCleanup(@() delete(p));
            cfg = load_config_yaml(p);
            tc.verifyEqual(cfg.tractography.termination.max_arc, 600, 'AbsTol', 1e-9);
            o = nim_config_to_options(cfg);
            tc.verifyEqual(o.max_steps, 3000);   % exact round trip
        end

        function maxStepsIsDerivedFromStepSoRefiningDoesNotTruncate(tc)
            % The failure mode this rework exists to remove: halving the step
            % must NOT halve how far a track may travel.
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            cfg = load_config_yaml(fullfile(tc.Root, 'config', 'ismrm2015.yml'));
            arc = cfg.tractography.termination.max_arc;
            steps = [0.5 0.25 0.125 0.0625];
            for s = steps
                c2 = nim_config_apply_overrides(cfg, {sprintf('integrator.step=%g', s)});
                o = nim_config_to_options(c2);
                tc.verifyEqual(o.max_steps, ceil(arc / s));
                tc.verifyEqual(o.max_arc, arc, 'AbsTol', 1e-9);
            end
        end

        % -------------------------------------------------------- overrides
        function overridesReachEveryScope(tc)
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            cfg = load_config_yaml(fullfile(tc.Root, 'config', 'ismrm2015.yml'));
            c2 = nim_config_apply_overrides(cfg, { ...
                'tractography.integrator.step=0.05', ...
                'interpolation.method=cubic', ...
                'interpolation.upsample=2', ...
                'preprocessing.run_eddy=false', ...
                'seeding.roi=[41,42]'});
            tc.verifyEqual(c2.tractography.integrator.step, 0.05);
            tc.verifyEqual(c2.tractography.interpolation.method, 'cubic');
            tc.verifyEqual(c2.tractography.interpolation.upsample, 2);
            tc.verifyFalse(c2.preprocessing.run_eddy);
            tc.verifyEqual(numel(c2.tractography.seeding.roi), 2);
        end

        function ambiguousBareLeafIsRejected(tc)
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            cfg = load_config_yaml(fullfile(tc.Root, 'config', 'ismrm2015.yml'));
            tc.verifyError(@() nim_config_apply_overrides(cfg, {'method=rk4'}), ...
                'nim_config_apply_overrides:ambiguousKey');
            tc.verifyError(@() nim_config_apply_overrides(cfg, {'fa_min=0.2'}), ...
                'nim_config_apply_overrides:ambiguousKey');
        end

        function unknownOverrideIsRejected(tc)
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            cfg = load_config_yaml(fullfile(tc.Root, 'config', 'ismrm2015.yml'));
            tc.verifyError(@() nim_config_apply_overrides(cfg, {'not_a_param=1'}), ...
                'nim_config_apply_overrides:unknownKey');
        end

        function freeFormStringsKeepTheirCase(tc)
            % Enum values are matched case-insensitively and normalised to the
            % canonical spelling; free-form strings must NOT be. Every string
            % value used to be lower()ed, which silently corrupted anything
            % case-sensitive - a path such as scoring_data_Renauld2023/ROI became
            % scoring_data_renauld2023/roi and then failed to exist.
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            d = tempname; mkdir(d); co = onCleanup(@() rmdir(d,'s'));
            f = fullfile(d, 'case.yml');
            fid = fopen(f,'w');
            fprintf(fid, 'preprocessing:\n  bundle_roi_dir: Some/MixedCase/Path\n');
            fprintf(fid, 'tractography:\n  integrator:\n    method: RK4\n');
            fclose(fid);
            c = load_config_yaml(f);
            tc.verifyEqual(c.preprocessing.bundle_roi_dir, 'Some/MixedCase/Path', ...
                'a free-form string must keep the case it was written in');
            tc.verifyEqual(c.tractography.integrator.method, 'rk4', ...
                'an enum must still be normalised to its canonical spelling');
        end

        % ------------------------------------------------------------ docs
        function documentationMatchesSchema(tc)
            % Guards the drift that made the old docs describe integration_order
            % while the code had moved on, and omit sel_power entirely.
            doc_path = fullfile(tc.Root, 'docs', 'YAML_CONFIG.md');
            tc.assertTrue(isfile(doc_path), 'docs/YAML_CONFIG.md is missing.');
            on_disk = fileread(doc_path);
            generated = nim_config_docs();
            tc.verifyEqual(strtrim(strrep(on_disk, sprintf('\r'), '')), ...
                           strtrim(strrep(generated, sprintf('\r'), '')), ...
                ['docs/YAML_CONFIG.md is out of date. Regenerate with ' ...
                 'nim_config_docs(''docs/YAML_CONFIG.md'').']);
        end

        function everySchemaKeyAppearsInTheDocs(tc)
            md = nim_config_docs();
            S = nim_config_schema();
            for i = 1:numel(S)
                p = split(S(i).path, '.');
                tc.verifyTrue(contains(md, sprintf('`%s`', p{end})), ...
                    sprintf('%s is not documented.', S(i).path));
            end
        end

        % ------------------------------------------------- round-trip write
        function writeThenReadIsStable(tc)
            w = warning('off','all'); cw = onCleanup(@() warning(w));
            f = dir(fullfile(tc.Root, 'config', '*.yml'));
            for i = 1:numel(f)
                src = fullfile(tc.Root, 'config', f(i).name);
                c1 = load_config_yaml(src);
                p = [tempname '.yml'];
                nim_config_write(c1, p);
                c2 = load_config_yaml(p);
                delete(p);
                o1 = nim_config_to_options(c1);
                o2 = nim_config_to_options(c2);
                tc.verifyEqual(o2, o1, sprintf('%s does not survive a write/read round trip.', f(i).name));
            end
        end
    end
end
