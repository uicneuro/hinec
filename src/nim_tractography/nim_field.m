function nim = nim_field(nim, options, nim_path)
%NIM_FIELD  Provision the DIRECTION FIELD a tractography run needs (step 2).
%
%   nim = nim_field(nim, options, nim_path)
%
%   THE BOUNDARY RULE THIS FILE EXISTS TO ENFORCE:
%     * the nim on disk is the DATASET (img, evec/eval, FA, masks, parcellation)
%       and nothing else - main.m never reads config.tractography;
%     * everything that depends on config.tractography (the field here) is
%       built PER RUN by runTractography;
%     * a per-run product is cached to a sidecar next to the nim only when it
%       costs more than a minute to rebuild.
%
%   Measured on data/ismrm2015/ismrm2015.mat (90x108x90, 33 volumes):
%     field: csd   nim_csd              122 s   -> cached by dataset and CSD settings
%
%   Cases:
%     'dti' (default) - nothing to do; the principal eigenvector is dataset (a).
%     'csd'           - FOD peaks (nim.peaks/npeaks/peak_w, optional fod_sh) via
%                       nim_csd or a supplied csd_peaks_file. Needed by ANY
%                       tracker running field=csd (hinec and stitching), so it
%                       is provisioned before the dispatch. Supplied peaks use
%                       the dataset's voxel-axis direction coordinates.
%
%   Also: with tractography.mmf.confidence cl_csd (the schema default since
%   2026-12-09, the zone of MMF-4s) or csd_peaks (algorithm mmf, hold or
%   march) the CSD peaks are provisioned as for 'csd', whatever the field, for
%   the confidence of the hold scheme (nim_tractography_mmf), and likewise
%   with tractography.mmf.follow csd_peaks (2026-12-03), which follows them
%   inside the zone. With cl_csd a dataset whose CSD peaks cannot be had (no
%   diffusion signal to fit them from) is not refused: the reason is printed,
%   the nim is returned without peaks, and the tracker takes the zone of CL
%   alone (its warning mmf:noCsd). csd_peaks, and a supplied peaks file that
%   is missing or invalid, stay errors. An options struct without
%   mmf_confidence asks for no peaks (the config pipeline always carries the
%   schema default).
%   With tractography.mmf.confidence cp (2026-12-16; the zone from the planar
%   shape of the tensor) the zone reads no CSD, but MMF-4s still starts its
%   zone seeds on the CSD peaks and pulls its coast toward them
%   (mmf.seed_highest_peak, mmf.coast_pull): the peaks are provisioned for those
%   where either is on, and as with cl_csd a dataset whose peaks cannot be had
%   is not refused (the tracker then tracks the seeds in trusted data only,
%   without the pull: its warnings mmf:noCsdSeeds and mmf:noCsdPull).
%
%   TRACKING IN A PLANE (tractography.planar xy | xz | yz, 2026-12-01; field dti):
%   the principal eigenvector of every voxel loses its component along the
%   normal of the plane (the third voxel axis for xy) and is brought back to
%   unit length, so that every tracker, which reads nim.evec(:,:,:,:,1), keeps
%   the coordinate of its seed along that axis (nim_tractography_mmf also leaves
%   the derivative along the normal out of its connection, which the coast of
%   mmf.hold would otherwise read). For a flat phantom, where the
%   fibres lie in the plane and that component is noise: on FiberCup (three
%   slices of tissue) the axis tilts out of the plane by a median of 4 degrees,
%   and 24 to 46% of the tracts of 2026-11-27/30 left the tissue through its top
%   or bottom before they reached an end region. The in-plane direction of each
%   voxel is unchanged; the eigenvalues, FA, the masks, the second and third
%   eigenvectors and the CSD peaks (the confidence of mmf.confidence csd_peaks)
%   are left as they are. An axis along the normal (in-plane part below 1e-6)
%   takes the in-plane part of the second eigenvector. none (default) = off.
%
%   nim_path is the path of the nim on disk; the sidecars are written beside it.

if nargin < 2 || isempty(options), options = struct(); end
if nargin < 3, nim_path = ''; end

fld = 'dti';
if isfield(options, 'field') && ~isempty(options.field)
    fld = lower(char(string(options.field)));
end

% Tracking in a plane (tractography.planar, 2026-12-01): checked before anything is provisioned.
plane = lower(char(string(getfield_default(options, 'planar', 'none'))));
if ~any(strcmp(plane, {'none', 'xy', 'xz', 'yz'}))
    error('nim_field:planar', 'tractography.planar must be none, xy, xz or yz, not ''%s''.', plane);
end
if ~strcmp(plane, 'none') && strcmp(fld, 'csd')
    error('nim_field:planarField', ...
        'tractography.planar %s is implemented for field: dti (the principal eigenvector), not for field: csd.', plane);
end

switch fld
case 'csd'
    nim = provision_csd(nim, options, nim_path);
otherwise
    fprintf('field=%s: principal eigenvector from the nim; nothing to provision\n', fld);
end

if ~strcmp(plane, 'none')
    nim = planar_axis(nim, plane);
end

% The mmf tracker's hold scheme can read its confidence from the number of CSD
% peaks (tractography.mmf.confidence csd_peaks, 2026-11-27, and cl_csd, 2026-12-09,
% the schema default) while it tracks the dti field: the peaks are provisioned as
% for field=csd (same settings, same cache). A missing mmf_confidence asks for none.
alg  = lower(char(string(getfield_default(options, 'algorithm', ''))));
conf = lower(char(string(getfield_default(options, 'mmf_confidence', 'cl'))));
hold = lower(char(string(getfield_default(options, 'mmf_hold', 'march'))));
foll = lower(char(string(getfield_default(options, 'mmf_follow', 'none'))));   % mmf.follow csd_peaks (2026-12-03) reads the peaks themselves
need_conf = any(strcmp(conf, {'csd_peaks', 'cl_csd'})) && ~(isfield(nim, 'npeaks') && ~isempty(nim.npeaks));
need_foll = strcmp(foll, 'csd_peaks') && ~(isfield(nim, 'peaks') && ~isempty(nim.peaks) && isfield(nim, 'npeaks') && ~isempty(nim.npeaks));
% mmf.confidence cp (2026-12-16) reads no CSD for its zone, but MMF-4s starts its zone seeds on the CSD
% peaks and pulls its coast toward them (mmf.seed_highest_peak, mmf.coast_pull; follow none): the peaks
% are provisioned for those. (cl and map ask for none, as before: their seeds stay in trusted data.)
seedp = getfield_default(options, 'mmf_seed_highest_peak', false);
pull  = getfield_default(options, 'mmf_coast_pull', 0);
seedp = (islogical(seedp) || isnumeric(seedp)) && isscalar(seedp) && seedp ~= 0;
pull  = isnumeric(pull) && isscalar(pull) && pull > 0;
need_seed = strcmp(conf, 'cp') && strcmp(foll, 'none') && (seedp || pull) && ...
            ~(isfield(nim, 'peaks') && ~isempty(nim.peaks) && isfield(nim, 'npeaks') && ~isempty(nim.npeaks));
if (need_conf || need_foll || need_seed) && any(strcmp(alg, {'', 'mmf'})) && ~strcmp(hold, 'none')
    if need_conf
        fprintf('mmf.confidence=%s: provisioning the CSD peaks for the confidence of the hold scheme\n', conf);
    elseif need_seed
        fprintf('mmf.confidence=cp: provisioning the CSD peaks for the zone seeds and the pull of the coast (mmf.seed_highest_peak, mmf.coast_pull)\n');
    else
        fprintf('mmf.follow=csd_peaks: provisioning the CSD peaks the hold scheme follows in the zone\n');
    end
    if need_seed
        % As with cl_csd below: a dataset whose peaks cannot be had is tracked, not refused (the tracker
        % warns mmf:noCsdSeeds and mmf:noCsdPull); a peaks file asked for by name stays an error.
        try
            nim = provision_csd(nim, options, nim_path);
        catch err
            if any(strcmp(err.identifier, {'nim_field:missingPeaksFile', 'nim_field:invalidPeaksFile'}))
                rethrow(err);
            end
            why = err.message;
            if ~all(isfield(nim, {'img', 'bval', 'bvec'}))
                why = 'the dataset has no diffusion signal to fit them from: nim.img, nim.bval, nim.bvec';
            end
            fprintf('mmf.confidence=cp: no CSD peaks for this dataset (%s); only the seeds in trusted data are tracked and the coast is not pulled\n', why);
        end
    elseif strcmp(conf, 'cl_csd') && ~need_foll
        % cl_csd is the default confidence of MMF-4s, and a dataset may have no CSD (Sehun, 2026-12-09:
        % "If there is no CSD, then use the CL zone."): where the peaks cannot be had the tracker takes
        % the zone of CL alone (warning mmf:noCsd). A supplied peaks file that is missing or invalid
        % stays an error: it was asked for by name.
        try
            nim = provision_csd(nim, options, nim_path);
        catch err
            if any(strcmp(err.identifier, {'nim_field:missingPeaksFile', 'nim_field:invalidPeaksFile'}))
                rethrow(err);
            end
            why = err.message;
            if ~all(isfield(nim, {'img', 'bval', 'bvec'}))
                why = 'the dataset has no diffusion signal to fit them from: nim.img, nim.bval, nim.bvec';
            end
            fprintf('mmf.confidence=cl_csd: no CSD peaks for this dataset (%s); the hold scheme takes the zone of CL alone, as mmf.confidence cl\n', why);
        end
    else
        nim = provision_csd(nim, options, nim_path);
    end
end
end

% ---------------------------------------------------------------------------

function nim = planar_axis(nim, plane)
% The principal eigenvector without its component along the normal of the plane,
% at unit length again (tractography.planar; see the header). Voxels without an
% axis (zero or not finite) are left as they are.
k    = find(strcmp(plane, {'yz', 'xz', 'xy'}));          % the voxel axis normal to the plane
tol  = 1e-6;
v1   = double(nim.evec(:, :, :, :, 1));
has  = all(isfinite(v1), 4) & sqrt(sum(v1 .^ 2, 4)) > 0;
p    = v1; p(:, :, :, k) = 0;
len  = sqrt(sum(p .^ 2, 4));
swap = has & len < tol;                                   % the axis lies along the normal
if any(swap(:)) && size(nim.evec, 5) >= 2
    v2 = double(nim.evec(:, :, :, :, 2)); v2(:, :, :, k) = 0; v2(~isfinite(v2)) = 0;
    m  = repmat(swap, [1 1 1 3]); p(m) = v2(m);
    len = sqrt(sum(p .^ 2, 4));
end
noax = has & len < tol;                                   % no in-plane direction at all
p    = p ./ max(len, tol); p(repmat(noax, [1 1 1 3])) = 0;
tilt = asind(min(abs(v1(:, :, :, k)) ./ max(sqrt(sum(v1 .^ 2, 4)), realmin), 1));
m    = repmat(has, [1 1 1 3]); v1(m) = p(m);
nim.evec(:, :, :, :, 1) = cast(v1, 'like', nim.evec);
sel = has;
if isfield(nim, 'mask') && ~isempty(nim.mask) && isequal(size(nim.mask), size(has)) && any(has(:) & nim.mask(:) > 0)
    sel = has & nim.mask > 0;
end
tmed = 0; tmax = 0;
if any(sel(:)), tmed = median(tilt(sel)); tmax = max(tilt(sel)); end
fprintf(['planar=%s: the component of the principal eigenvector along voxel axis %d is set to zero in %d voxels ' ...
         '(tilt out of the plane: median %.1f deg, largest %.1f deg in the mask); %d took the second eigenvector, %d have no in-plane axis\n'], ...
        plane, k, nnz(has), tmed, tmax, nnz(swap & ~noax), nnz(noax));
end

function nim = provision_csd(nim, options, nim_path)
% CSD FOD peaks are needed by ANY tracker running field=csd (hinec and stitching), so
% provision them BEFORE the algorithm dispatch. The cached sidecar includes every
% CSD setting, so a requested configuration never inherits stale embedded peaks.

source_file = getfield_default(options, 'csd_peaks_file', '');
if ~isempty(source_file)
    source_file = char(string(source_file));
    if ~isfile(source_file)
        error('nim_field:missingPeaksFile', 'CSD peaks file not found: %s', source_file);
    end
    source = load(source_file, 'peaks', 'npeaks', 'peak_w');
    required = {'peaks', 'npeaks', 'peak_w'};
    if ~all(isfield(source, required))
        error('nim_field:invalidPeaksFile', ...
            'CSD peaks file must contain peaks, npeaks, and peak_w.');
    end
    dims = size(nim.FA);
    npeak_slots = size(source.peaks, 4);
    if ~isequal(size(source.peaks, [1 2 3]), dims) || ...
            size(source.peaks, 5) ~= 3 || npeak_slots < 1 || ...
            ~isequal(size(source.npeaks), dims) || ...
            ~isequal(size(source.peak_w, [1 2 3]), dims) || ...
            size(source.peak_w, 4) ~= npeak_slots || ...
            any(source.npeaks(:) < 0) || ...
            any(source.npeaks(:) > npeak_slots) || ...
            any(source.npeaks(:) ~= floor(source.npeaks(:)))
        error('nim_field:invalidPeaksFile', ...
            'CSD peaks file dimensions or values do not match the dataset.');
    end
    active = reshape(1:npeak_slots, [1 1 1 npeak_slots]) <= source.npeaks;
    active_vectors = repmat(active, [1 1 1 1 3]);
    if any(~isfinite(source.peaks(active_vectors))) || ...
            any(~isfinite(source.peak_w(active))) || ...
            any(source.peak_w(active) < 0)
        error('nim_field:invalidPeaksFile', ...
            'CSD peaks file has invalid values in active peak slots.');
    end
    % MRtrix peak exporters may encode unused slots as NaN. They are never
    % selected (npeaks excludes them), so normalize them to zero on import.
    source.peaks(~active_vectors) = 0;
    source.peak_w(~active) = 0;
    nim.peaks = source.peaks;
    nim.npeaks = source.npeaks;
    nim.peak_w = source.peak_w;
    fprintf('field=csd: using supplied deterministic peak field from %s\n', source_file);
    return;
end

% The peak field changes with every option below. A dataset-only cache name
% silently reused peaks fitted under a different configuration.
csd_opts = struct('lmax', 4, 'n_iter', 50, 'peak_thresh', 0.2, ...
                  'peak_min_sep', 45, 'max_peaks', 3);
csd_keys = {'lmax', 'n_iter', 'peak_thresh', 'peak_min_sep', 'max_peaks'};
for ci = 1:numel(csd_keys)
    ck = ['csd_' csd_keys{ci}];
    if isfield(options, ck) && ~isempty(options.(ck))
        csd_opts.(csd_keys{ci}) = options.(ck);
    end
end
% Super-resolved CSD (2026-12-22) joins the cache name only when on, so the
% caches of every earlier setting keep their names.
if isfield(options, 'csd_super_resolution') && ~isempty(options.csd_super_resolution) && logical(options.csd_super_resolution)
    csd_opts.super_resolution = true;
    csd_keys{end+1} = 'super_resolution';
end
csd_cache = field_cache_path(nim_path, 'csd', csd_opts, csd_keys);
if ~isempty(csd_cache) && isfile(csd_cache)
    fprintf('field=csd: loading cached CSD FOD from %s\n', csd_cache);
    Sc = load(csd_cache);
    nim.peaks = Sc.peaks; nim.npeaks = Sc.npeaks; nim.peak_w = Sc.peak_w;
    if isfield(Sc, 'fod_sh'), nim.fod_sh = Sc.fod_sh; end
else
    fprintf('field=csd: computing CSD FOD peaks (nim_csd)...\n');
    nim = nim_csd(nim, csd_opts);
    if ~isempty(csd_cache)
        try
            peaks = nim.peaks; npeaks = nim.npeaks; peak_w = nim.peak_w; %#ok<NASGU>
            if isfield(nim, 'fod_sh')
                fod_sh = nim.fod_sh; %#ok<NASGU>
                save(csd_cache, 'peaks', 'npeaks', 'peak_w', 'fod_sh', '-v7.3');
            else
                save(csd_cache, 'peaks', 'npeaks', 'peak_w', '-v7.3');
            end
            fprintf('  cached CSD FOD -> %s\n', csd_cache);
        catch
            % non-fatal: proceed without caching
        end
    end
end
end

function path = field_cache_path(nim_path, field, values, keys)
% IEEE-754 hex keeps distinct numeric settings from sharing a cache name.
path = '';
if isempty(nim_path), return; end
parts = cell(1,numel(keys));
for k = 1:numel(keys)
    key = keys{k};
    parts{k} = [key '_' num2hex(double(values.(key)))];
end
tag = strjoin(parts,'_');
path = regexprep(nim_path,'\.mat$',['_' field '_' tag '.mat']);
end

function value = getfield_default(s,key,fallback)
if isfield(s,key) && ~isempty(s.(key)), value=s.(key); else, value=fallback; end
end
