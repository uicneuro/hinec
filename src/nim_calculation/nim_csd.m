function nim = nim_csd(nim, options)
% nim_csd: Constrained Spherical Deconvolution (Tournier 2007), single-shell,
% implemented natively in MATLAB. Produces a fiber orientation distribution (FOD)
% per voxel and extracts peaks into the SAME interface the multi-directional
% tracker consumes (nim.peaks / nim.npeaks), so CSD and the DTI-field
% reconstruction are interchangeable upstream of tractography.
%
% Pipeline (single-shell, single-tissue):
%   1. real SH fit of the DW signal (design matrix from bvecs, lmax)
%   2. single-fiber response function from high-FA/high-cl voxels
%   3. constrained spherical deconvolution (iterative non-negativity, Tournier07)
%   4. peak extraction from the FOD
%
% Arguments:
%   nim     - struct with .img (or .img_bi + .img_b0), .bval, .bvec, .evec,
%             .eval, .FA, .mask.
%   options - struct; uses:
%       .lmax          SH order (default 4; capped by #directions unless
%                      super_resolution is set)
%       .super_resolution  true: when lmax needs more SH coefficients than there
%                      are DW directions, fit the FOD straight to the DW samples
%                      (super-resolved CSD, Tournier 2007 sec. 2.4, as MRtrix
%                      dwi2fod csd does) instead of lowering lmax (default false)
%       .sf_fa         FA threshold for single-fiber response voxels (0.7)
%       .fod_lambda    non-negativity regularization weight (1.0)
%       .fod_thresh    FOD amplitude treated as "negative" (0.1 * mean)
%       .n_iter        CSD iterations (50)
%       .peak_thresh   min peak amplitude, fraction of max FOD (0.2)
%       .peak_min_sep  min angular peak separation, degrees (45)
%       .max_peaks     max peaks kept per voxel (3)
%       .response      [optional] precomputed zonal response r_l (row) to skip est.
%
% Returns nim with .peaks, .npeaks, .peak_w, .fod_sh (SH FOD coeffs), .response.

if nargin < 2, options = struct(); end
o = @(f,d) getdef(options,f,d);
sf_fa      = o('sf_fa',0.7);
fod_lambda = o('fod_lambda',1.0);
n_iter     = o('n_iter',50);
peak_thresh= o('peak_thresh',0.2);
peak_sep   = o('peak_min_sep',45);
max_peaks  = o('max_peaks',3);

dims = size(nim.FA);

% ---- gradient table & DW signal --------------------------------------------
bval = nim.bval(:);
bvec = nim.bvec;                          % [Nvol x 3]
dw = bval > max(bval)*0.5;                % DW volumes (single shell)
b0 = bval <= max(bval)*0.1;
g = bvec(dw,:);                           % DW directions
g = g ./ max(sqrt(sum(g.^2,2)),1e-9);
ndir = size(g,1);

lmax = o('lmax', 4);   % see nim_config_schema: lmax 6 overfits 32 directions
superres = logical(o('super_resolution', false)) && (lmax+1)*(lmax+2)/2 > ndir;
if ~superres
    while (lmax+1)*(lmax+2)/2 > ndir && lmax > 2, lmax = lmax - 2; end   % cap by #dirs
end
fprintf('CSD: %d DW dirs, lmax=%d (%d SH coeffs)%s\n', ndir, lmax, (lmax+1)*(lmax+2)/2, ...
        repmat(' super-resolved', 1, superres));

% signal attenuation S/S0
img = double(nim.img);
S0 = mean(img(:,:,:,b0), 4); S0(S0<=0) = NaN;
Sdw = img(:,:,:,dw);
A = Sdw ./ S0;                            % [D1 D2 D3 ndir] attenuation

if isfield(nim,'mask') && ~isempty(nim.mask), brain = nim.mask>0.5; else, brain = nim.FA>0.05; end
if superres
    [Fsh, r, vidx] = csd_superres(nim, A, g, lmax, sf_fa, brain, fod_lambda, n_iter, o('response',[]));
    ncoef = size(Fsh,1);
else
% ---- real SH design matrix for the DW directions ---------------------------
B = real_sh_basis(g, lmax);              % [ndir x ncoef]
ncoef = size(B,2);
% least-squares SH fit operator (with light Tikhonov for stability)
Binv = (B'*B + 1e-3*eye(ncoef)) \ B';

% fit signal SH per voxel (vectorized over voxels)
Avox = reshape(A, [], ndir)';            % [ndir x Nvox]
bad = any(isnan(Avox),1) | ~brain(:)';
Avox(:,bad) = 0;
Ssh = Binv * Avox;                        % [ncoef x Nvox] signal SH

% ---- response function (single-fiber) --------------------------------------
if ~isempty(o('response',[]))
    r = o('response',[]); r = r(:)';
else
    r = estimate_response(nim, A, g, lmax, sf_fa, brain);
end
fprintf('CSD: response zonal r_l = [%s]\n', num2str(r, '%.3g '));

% ---- forward convolution operator C (FOD SH -> signal SH) -------------------
% Axially-symmetric kernel: per order l, s_lm = f_lm * sqrt(4pi/(2l+1)) * r_l.
cscale = zeros(1, ncoef);
ci = 1;
for l = 0:2:lmax
    fac = sqrt(4*pi/(2*l+1)) * r(l/2+1);
    for m = -l:l, cscale(ci) = fac; ci = ci + 1; end
end
C = diag(cscale);                         % signal_sh = C * fod_sh

% ---- constrained spherical deconvolution -----------------------------------
% Directions for the non-negativity constraint (dense, ~300 on the hemisphere).
Uc = sphere_dirs(300);
Bc = real_sh_basis(Uc, lmax);            % [Ncon x ncoef] FOD-amp evaluator
tau = 0.1;                                % negativity threshold (fraction of mean amp)

CtC = C'*C;
Cts = C' * Ssh;                           % [ncoef x Nvox]
% initial FOD: unconstrained deconvolution
Fsh = (CtC + 1e-2*eye(ncoef)) \ Cts;

vidx = find(brain(:) & ~bad');
fprintf('CSD: deconvolving %d voxels (%d iters)...\n', numel(vidx), n_iter);
L2fixed = fod_lambda^2;
for it = 1:n_iter
    amp = Bc * Fsh(:, vidx);              % [Ncon x Nv] FOD amplitudes
    meanamp = mean(max(amp,0), 1) + 1e-9;
    for jj = 1:numel(vidx)
        v = vidx(jj);
        a = amp(:, jj);
        neg = a < tau * meanamp(jj);
        if ~any(neg), continue; end
        Ln = Bc(neg, :);
        M = CtC + L2fixed * (Ln'*Ln);
        Fsh(:, v) = M \ Cts(:, v);
    end
end
end   % superres

% ---- peak extraction --------------------------------------------------------
Up = sphere_dirs(600);                    % finer grid for peaks
Bp = real_sh_basis(Up, lmax);
% Neighbour lists on the sampling grid, so a peak can be required to be a LOCAL
% MAXIMUM. Without this, peak finding degenerates into "well separated samples
% above a threshold": on a smooth single-fibre FOD the shoulder of the one true
% peak sits above threshold and further than peak_min_sep from its summit, so it
% is accepted as a second fibre. That reported >= 2 peaks in 100% of brain voxels
% at every lmax - including lmax=2, where a degree-2 FOD is a quadratic form and
% cannot have two maxima at all. Computed once here, not per voxel.
NBidx = grid_neighbours(Up, 10);
peaks  = zeros([dims, max_peaks, 3]);
npeaks = zeros(dims);
peak_w = zeros([dims, max_peaks]);
for jj = 1:numel(vidx)
    v = vidx(jj);
    amp = Bp * Fsh(:, v);
    [pk_dirs, pk_amp] = find_peaks(Up, amp, peak_thresh, peak_sep, max_peaks, NBidx);
    m = size(pk_dirs,1);
    [x,y,z] = ind2sub(dims, v);
    for k = 1:m
        peaks(x,y,z,k,:) = pk_dirs(k,:);
        peak_w(x,y,z,k)  = pk_amp(k);
    end
    npeaks(x,y,z) = m;
end

nim.fod_sh = reshape(Fsh', [dims, ncoef]);
nim.response = r;
nim.peaks = peaks; nim.npeaks = npeaks; nim.peak_w = peak_w;
fprintf('CSD: multi-peak voxels: %d (%.1f%% of brain)\n', nnz(npeaks>=2), 100*nnz(npeaks>=2)/nnz(brain));
end


% ===========================================================================
function [Fsh, r, vidx] = csd_superres(nim, A, g, lmax, sf_fa, brain, fod_lambda, n_iter, r)
% Super-resolved CSD (Tournier 2007, sec. 2.4): the FOD at lmax is fitted
% straight to the ndir DW samples, a = Q f with Q = B(g,lmax) * diag(conv), and
% the non-negativity constraint rows supply what the ndir < ncoef samples cannot.
% Start: the unconstrained fit at lmax 4 (the low-order FOD), zero above. Then
% per voxel, re-solve with the rows where the FOD falls below tau * the mean
% amplitude of the starting FOD, until that set stops changing or n_iter.
% The response is the zonal (m = 0) fit in the fibre frame, which needs only
% lmax/2+1 unknowns and so stays overdetermined at any lmax.
ndir = size(g,1);
if isempty(r), r = estimate_response_zonal(nim, A, g, lmax, sf_fa, brain); end
r = r(:)';
fprintf('CSD: response zonal r_l = [%s]\n', num2str(r, '%.3g '));
B = real_sh_basis(g, lmax);
ncoef = size(B,2);
cscale = zeros(1, ncoef); ci = 1;
for l = 0:2:lmax
    fac = sqrt(4*pi/(2*l+1)) * r(l/2+1);
    for m = -l:l, cscale(ci) = fac; ci = ci + 1; end
end
Q = B * diag(cscale);                         % [ndir x ncoef] FOD SH -> DW samples
Uc = sphere_dirs(300);
Bc = real_sh_basis(Uc, lmax);
tau = 0.1;
% Constraint weight scaled to the forward operator, as MRtrix does
% (lambda * |Q| * ndir / Ncon), so fod_lambda = 1 means the same at any lmax.
lam = fod_lambda * norm(Q) * ndir / size(Bc,1);
QtQ = Q'*Q;
ridge = 1e-6 * trace(QtQ) / ncoef;            % keeps M solvable when few rows are negative
n4 = min(15, ncoef);
Q4 = Q(:, 1:n4);
P4 = (Q4'*Q4 + 1e-2*eye(n4)) \ Q4';

dims = size(nim.FA);
Avox = reshape(A, [], ndir)';
bad = any(isnan(Avox),1) | ~brain(:)';
Avox(:,bad) = 0;
vidx = find(brain(:) & ~bad');
Fsh = zeros(ncoef, prod(dims));
Fsh(1:n4, vidx) = P4 * Avox(:, vidx);
Qta = Q' * Avox(:, vidx);
fprintf('CSD: super-resolved deconvolution of %d voxels (up to %d iters)...\n', numel(vidx), n_iter);
amp0 = Bc * Fsh(:, vidx);
thr = tau * mean(max(amp0,0), 1);
niter_used = zeros(1, numel(vidx));
for jj = 1:numel(vidx)
    v = vidx(jj);
    f = Fsh(:, v);
    prev = false(size(Bc,1),1);
    for it = 1:n_iter
        neg = (Bc * f) < thr(jj);
        if it > 1 && isequal(neg, prev), break; end
        Ln = Bc(neg, :);
        f = (QtQ + lam^2 * (Ln'*Ln) + ridge*eye(ncoef)) \ Qta(:, jj);
        prev = neg;
    end
    Fsh(:, v) = f;
    niter_used(jj) = it;
end
fprintf('CSD: super-resolved iterations: median %g, max %g\n', median(niter_used), max(niter_used));
end

function r = estimate_response_zonal(nim, A, g, lmax, sf_fa, brain)
% As estimate_response, but fitting only the zonal (m = 0) harmonics in the
% fibre frame, the only non-zero ones of an axially symmetric response.
[idx, e1, dims] = response_voxels(nim, sf_fa, brain);
nl = lmax/2 + 1;
acc = zeros(1, nl); cnt = 0;
for ii = 1:numel(idx)
    [x,y,z] = ind2sub(dims, idx(ii));
    f = squeeze(e1(x,y,z,:))'; nf=norm(f); if nf<1e-6, continue; end; f=f/nf;
    a = squeeze(A(x,y,z,:)); if any(isnan(a)), continue; end
    glocal = (rot_to_z(f) * g')';
    Z = zeros(size(g,1), nl); li = 0;
    for l = 0:2:lmax
        li = li + 1;
        P = legendre(l, glocal(:,3)');
        Z(:, li) = sqrt((2*l+1)/(4*pi)) * P(1,:)';
    end
    c = (Z'*Z + 1e-6*eye(nl)) \ (Z' * a);
    acc = acc + c'; cnt = cnt + 1;
end
r = acc / max(cnt,1);
end

% ===========================================================================
function r = estimate_response(nim, A, g, lmax, sf_fa, brain)
% Single-fiber response as zonal harmonics r_l (l=0,2,..,lmax): for each
% single-fiber voxel, rotate its DW directions into the fiber frame (e1 -> +z),
% fit the attenuation to the real SH basis, and take the zonal (m=0) coefficients
% -- which are the only non-zero ones for an axially symmetric response. Average
% over voxels. This is the correct, orthonormal projection (my earlier Legendre-
% on-|cos| fit was non-orthogonal and mis-scaled r_2 vs r_0).
[idx, e1, dims] = response_voxels(nim, sf_fa, brain);

nl = lmax/2 + 1;
zidx = zeros(1,nl); col=0; li=0;
for l = 0:2:lmax, li=li+1; zidx(li) = col + (l+1); col = col + (2*l+1); end  % m=0 positions
acc = zeros(1, nl); cnt = 0;
for ii = 1:numel(idx)
    [x,y,z] = ind2sub(dims, idx(ii));
    f = squeeze(e1(x,y,z,:))'; nf=norm(f); if nf<1e-6, continue; end; f=f/nf;
    a = squeeze(A(x,y,z,:)); if any(isnan(a)), continue; end
    R = rot_to_z(f);                       % rotates f -> +z
    glocal = (R * g')';                    % DW dirs in fiber frame
    Bl = real_sh_basis(glocal, lmax);
    c = (Bl'*Bl + 1e-3*eye(size(Bl,2))) \ (Bl' * a);
    acc = acc + c(zidx)'; cnt = cnt + 1;
end
r = acc / max(cnt,1);
end

function [idx, e1, dims] = response_voxels(nim, sf_fa, brain)
% Single-fibre voxels for the response: high FA and line-like tensors, with a
% ranked fallback for data that have none (see the warning below).
l1 = nim.eval(:,:,:,1); l2 = nim.eval(:,:,:,2); l3 = nim.eval(:,:,:,3);
S = l1+l2+l3; Sg=S; Sg(Sg<=0)=1; cl = (l1-l2)./Sg;
sf = brain & (nim.FA > sf_fa) & (cl > 0.4);
idx = find(sf);
if numel(idx) < 20, sf = brain & (nim.FA > sf_fa-0.15); idx = find(sf); end
if numel(idx) < 20
    % Physical phantoms and low-anisotropy in-vivo acquisitions can have no
    % voxel near the conventional FA=0.7 response threshold. Returning an
    % all-zero response in that case silently destroys the entire FOD field.
    % Fall back to the most line-like 5% of valid brain tensors. FA*cl ranks
    % jointly by anisotropy and prolate shape while keeping at least 20 voxels
    % for a stable average. This only changes the otherwise-degenerate case.
    valid = brain & isfinite(nim.FA) & isfinite(cl) & (S > 0);
    cand = find(valid);
    score = nim.FA(cand) .* max(cl(cand), 0);
    [~, order] = sort(score, 'descend');
    nsel = min(numel(cand), max(20, ceil(0.05 * nnz(brain))));
    idx = cand(order(1:nsel));
    warning('nim_csd:adaptiveResponse', ...
        ['Fewer than 20 voxels met the fixed single-fiber response thresholds. ' ...
         'Using the top %d/%d valid brain tensors ranked by FA*linearity.'], ...
        nsel, nnz(brain));
end
if isempty(idx)
    error('nim_csd:noResponseVoxels', ...
        'No valid tensor voxels are available to estimate the CSD response.');
end
dims = size(nim.FA);
e1 = nim.evec(:,:,:,:,1);
end

function R = rot_to_z(f)
% rotation matrix taking unit vector f to +z.
z = [0 0 1];
v = cross(f, z); s = norm(v); c = dot(f, z);
if s < 1e-8
    if c > 0, R = eye(3); else, R = diag([1 -1 -1]); end
    return;
end
vx = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0];
R = eye(3) + vx + vx*vx*((1-c)/s^2);
end

% ===========================================================================
function B = real_sh_basis(dirs, lmax)
% Real, symmetric (even-order) SH basis, MRtrix ordering: for each even l,
% m = -l..l; m<0 -> sqrt2*Im(Ylm), m=0 -> Yl0, m>0 -> sqrt2*Re(Ylm).
n = size(dirs,1);
[phi, theta] = cart2sphr(dirs);           % theta=polar from +z, phi azimuth
ncoef = 0; for l=0:2:lmax, ncoef = ncoef + (2*l+1); end
B = zeros(n, ncoef);
col = 1;
for l = 0:2:lmax
    Pl = legendre(l, cos(theta(:)'));     % [(l+1) x n], rows m=0..l
    for m = -l:l
        am = abs(m);
        % normalization for real SH
        Nlm = sqrt((2*l+1)/(4*pi) * factorial(l-am)/factorial(l+am));
        P = Pl(am+1, :)';
        if m < 0
            B(:,col) = sqrt(2) * Nlm * P .* sin(am*phi(:));
        elseif m == 0
            B(:,col) = Nlm * P;
        else
            B(:,col) = sqrt(2) * Nlm * P .* cos(am*phi(:));
        end
        col = col + 1;
    end
end
end

function [phi, theta] = cart2sphr(d)
d = d ./ max(sqrt(sum(d.^2,2)),1e-9);
theta = acos(max(-1,min(1,d(:,3))));
phi = atan2(d(:,2), d(:,1));
end

function U = sphere_dirs(n)
% ~n roughly-uniform directions on the sphere (Fibonacci lattice).
k = (0:n-1)';
ga = pi*(3-sqrt(5));
z = 1 - 2*(k+0.5)/n;
rho = sqrt(max(0,1-z.^2));
ph = ga*k;
U = [rho.*cos(ph), rho.*sin(ph), z];
end

function [dirs, amps] = find_peaks(U, amp, thr, sep_deg, maxp, NBidx)
% Local maxima of amp over directions U (undirected: antipodes are folded by the
% separation test, since an FOD built from even harmonics is antipodally
% symmetric).
%
% A candidate must be a LOCAL MAXIMUM on the sampling grid - greater than or
% equal to each of its nearest neighbours - before the amplitude threshold and
% the separation test are applied. Dropping that requirement turns this function
% into "pick well-separated bright samples", which reports a second fibre on the
% flank of every single-fibre voxel.
mx = max(amp);
if mx <= 0, dirs = zeros(0,3); amps = []; return; end
islocal = amp >= max(amp(NBidx), [], 2);
cand = find(amp > thr*mx & islocal);
[~, ord] = sort(amp(cand), 'descend');
cand = cand(ord);
dirs = zeros(0,3); amps = [];
cs = cos(deg2rad(sep_deg));
for i = 1:numel(cand)
    d = U(cand(i), :);
    keep = true;
    for j = 1:size(dirs,1)
        if abs(d * dirs(j,:)') > cs, keep = false; break; end   % too close (undirected)
    end
    if keep
        dirs(end+1,:) = d; amps(end+1,1) = amp(cand(i)); %#ok<AGROW>
        if size(dirs,1) >= maxp, break; end
    end
end
end

function val = getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), val=s.(f); else, val=d; end, end

function NBidx = grid_neighbours(U, K)
% K angularly-nearest neighbours of each sampling direction, undirected. Built
% once for the whole volume: doing it per voxel would be O(N^2) per voxel.
    D = abs(U*U');                 % undirected similarity; 1 = same axis
    D(1:size(D,1)+1:end) = -1;     % exclude self
    [~, ord] = sort(D, 2, 'descend');
    NBidx = ord(:, 1:K);
end
