function [intNegNode, intPosNode, EAFr, axial] = cdk2d(nFibers, yAdvance, propDir, activeNode, radfib, isRef, nodesPerLen, directSrc, peakRatio)
% ParallelFiber.m
% Generalizeød multi-fiber extension of SingleFiber.m: nFibers parallel
% myelinated fibers, each carrying a single-lobe dipole on its ACTIVE node
% (activeNode, default the SECOND node; see below).  The dipole
% sources are summed into a single forcing duFull, and the Poisson problem
%   -(U_xx + U_yy) = duFull   (homogeneous Neumann)
% is solved with SolvePoissonFDM_N and plotted in figure 3 (cf. SingleFiber.m).
%
% yAdvance sets the +y offset of each fiber, so the fibers can be MISALIGNED
% (staggered) along the fiber axis (cf. MisAlignedFiber.m).  Pass a 1 x nFibers
% VECTOR to place each fiber independently: yAdvance(f) is fiber f's own advance
% relative to the common base edge (e.g. [0 0.008 0.003] advances fiber 2 by
% 0.008 and fiber 3 by 0.003, leaving fiber 1 at the base).  A SCALAR keeps the
% original cumulative behaviour -- fiber f is advanced by (f-1)*yAdvance, i.e. a
% uniform stagger of yAdvance between neighbours.  yAdvance = 0 (default) leaves
% the fibers alignedclean
%
% propDir sets the action-potential propagation direction PER FIBER: +1 = +y
% (default), -1 = -y.  Reversing a fiber rotates its dipole 180 deg about the
% node centre (theta = pi in CreateDipoleSource), swapping the +/- lobes across
% the node -- the spatial signature of a wave travelling the other way.  Pass a
% scalar to apply one direction to every fiber, or a 1 x nFibers vector to set
% each fiber independently (e.g. [1 -1] = a counter-propagating pair).
%
% radfib sets the FIBER BUNDLE RADIUS r_f PER FIBER (default 0.1 cm), which fixes
% that fiber's extracellular potential amplification factor
%   Z_e = pi * rho_f * g^2 * r_f^2,
% the total axoplasm cross-section of the bundle -- the number of synchronously
% active axons it represents (Schmidt et al. 2021).  Each fiber's dipole source is
% scaled by its OWN Z_e before the sources are summed into duFull, so a THICK
% bundle (large r_f) radiates a proportionally stronger extracellular potential;
% Z_e = 1 at r_f = 1/(g*sqrt(pi*rho_f)) ~ 0.7884789 for rho_f = g = 0.8.  Like propDir and
% yAdvance: pass a scalar to give every fiber the same radius, or a 1 x nFibers
% vector to set each fiber independently (e.g. [0.1 0.05]).
%
% Note that radfib sets the Z_e AMPLITUDE only; it does not reshape the dipole.
% The lobe shape (A, c) is CreateDipoleSource's separate fr argument, left at its default
% fit A = -13430, c = 0.00414 -- which is the fitted lobe for the whole range
% r_f <= 0.1.  For a macroscopic bundle (r_f ~ 0.5) pass fr = 0.5 to
% CreateDipoleSource below to pick up the A = -14490, c = 0.00405 fit instead.
%
% RETURNS intNegNode, intPosNode (1 x nFibers): the negative-/positive-part
% integrals (EAF^-, EAF^+) of the recovered Laplacian over each fiber's SECOND
% (active) node, each DIVIDED by the MAGNITUDE of the corresponding integral
% of an ISOLATED SINGLE fiber (nFibers = 1, no advance, forward-propagating)
% with the SAME radfib value:
%   EAF^-_r = EAF^- / |EAF^-_{1F}|   (negative, ~ -1)
%   EAF^+_r = EAF^+ / |EAF^+_{1F}|   (positive, ~ +1)
% so each ratio KEEPS ITS LOBE'S SIGN; |ratio| = 1 means "identical to the
% isolated fiber" and the deviation of |ratio| from 1 measures the multi-fiber
% interaction.  The references are obtained by re-running this function in
% reference mode (see isRef), once per DISTINCT radfib value -- one extra
% spectral solve each.
%
% Third output EAFr (1 x nFibers): the deviation of the NET node integral
% EAF = EAF^- + EAF^+ (the residual of the two nearly cancelling lobes) from
% the isolated single fiber's net integral at the same radfib, AS A PERCENT OF
% THE LOBE MAGNITUDE:
%   EAFr = 100*(EAF - EAF_{1F})/|EAF^-_{1F}|   (0 = same as the isolated fiber).
% With the default symmetric source the isolated fiber's EAF_{1F} is an EXACT
% zero -- its node integration keeps only the antisymmetric part of the
% recovered Laplacian, so EAF^+ = -EAF^- by construction -- and EAFr is then
% simply the fiber's net EAF as a percent of its lobe.
% Figure 5 labels each active node on two sides: above its NEGATIVE lobe,
% EAR = -EAF, where EAF is DEFINED as the negative-part node integral
% intNegNode (the former EAF^-), in mV, and below the node (where max(EAF)
% used to be printed) its percent deviation from the isolated fiber at the same
% radfib, EAR_r = |100*(EAF - EAF_1F)/|EAF_1F|| (0 = as isolated).  Both
% labels are LaTeX-rendered and shown for any nFibers.  The peak
% density max(EAF) is still computed (lapMinNode, 4th output) but not printed.
% The former net label (EAF^- + EAF^+, or its percent deviation) is gone.
%
% isRef (internal, default false): reference mode.  When true, every figure
% and report is skipped and the function returns the RAW second-node integrals
% (first two outputs only) right after they are computed -- used only by the
% normalization step above to obtain the single-fiber reference values.
%
% Fourth output axial (struct, [] in reference mode): the CENTRE-LINE profiles
% of every fiber -- axial.y{f} (axial coordinate), axial.lap{f} (the EAF density,
% i.e. the recovered Laplacian U_yy of phi_e on the axis) and axial.phie{f}
% (phi_e itself), plus axial.xc (fiber centres), axial.nodeWin{f} (nNodes x 2
% [y_bottom y_top] of each node) and axial.activeNode (1 x nFibers: the row of
% nodeWin{f} holding fiber f's dipole).  Used by figure 6 of PlotMisAlignedL1New.m.
%
% activeNode (4th argument, default 2) selects WHICH NODE of each fiber carries
% the dipole:
% node 1 is the bottom end cap, node nNodes the top one, and nodes 2..nNodes-1
% are interior (nNodes is set with the fiber pattern below; the domain height
% follows it).  Pass a scalar to put every fiber's dipole
% on the same node, or a 1 x nFibers vector to choose per fiber (e.g. [2 1] puts
% fiber 2's dipole on its bottom node).  Everything that refers to "the active
% node" -- the dipole position ycAll/y1All, the EAF node mask and node integrals,
% the node outlines and zoom windows of the figures, axial.activeNode and the
% "node above" report -- follows this choice.  The single-fiber reference of the
% normalization is solved with the SAME active node, once per distinct
% (radfib, activeNode) pair, so a cap-node dipole is compared with an isolated
% cap-node dipole (the Neumann wall sits 0.04 cm past a cap node and changes the
% field there).

if nargin < 1, nFibers  = 2; end    % default: two fibers
if nargin < 2 || isempty(yAdvance), yAdvance = 0; end   % +y offset per fiber (0 = aligned)
if nargin < 3 || isempty(propDir), propDir = ones(1, nFibers); end  % +1 = +y, -1 = -y
if isscalar(propDir), propDir = propDir * ones(1, nFibers); end      % broadcast to all
% activeNode (4th argument, default 2): the node of each fiber that carries the
% dipole, a scalar (same node for every fiber) or a 1 x nFibers vector.
% Range-checked against nNodes once the fiber pattern is defined below.
if nargin < 4 || isempty(activeNode), activeNode = 2; end
if nargin < 5 || isempty(radfib), radfib = 0.7884789; end     % fiber bundle radius r_f (cm)
if nargin < 6 || isempty(isRef), isRef = false; end   % reference (single-fiber) mode
if nargin < 7 || isempty(nodesPerLen), nodesPerLen = 1000; end  % GLL nodes per unit length (see the solve below)
% directSrc (default false): build the Poisson forcing by PROJECTING the analytic
% dipole onto the GLL basis (fine-quadrature Galerkin load over each node box)
% instead of depositing the fine plotting-grid field with cloud-in-cell.
% Deposition carries an O(h^2) error whose sign and size depend on how the
% narrow lobes straddle each new grid (a phase error), and that jitter --
% amplified ~150x by the +/- lobe cancellation -- is what makes the NET node
% integral fluctuate under resolution changes.  The projection removes that
% noise source; what remains is limited by the sharp node mask inside
% CreateDipoleSource.
if nargin < 8 || isempty(directSrc), directSrc = false; end
% peakRatio (default 1): |positive peak| / |negative peak| of each fiber's dipole
% lobe pair, forwarded to CreateDipoleSource.  THE KERNEL DEFAULTS TO THE
% SYMMETRIC DIPOLE, deliberately NOT inheriting CreateDipoleSource's Table-A2
% default (859/515): with peakRatio = 1 the source, and hence U and U_yy, are
% antisymmetric about the node centre, so the ISOLATED fiber's node integrals
% satisfy EAF^+ = -EAF^- exactly and its net EAF vanishes IDENTICALLY BY
% SYMMETRY -- any nonzero net in a multi-fiber run is then pure interaction.
% Pass 859/515 explicitly to study the measured CSD peak asymmetry instead.
if nargin < 9 || isempty(peakRatio), peakRatio = 1; end

% Type-check before the size check: a char vector of the right length (e.g. 'abc'
% with nFibers = 3) would otherwise pass as its character codes and silently give
% every fiber a ~100 cm radius.
if ~isnumeric(radfib) || ~isreal(radfib)
    error('ParallelFiber:radfibType', ...
          'radfib must be a real numeric scalar or vector (got %s).', class(radfib));
end

% radfib -> radfibAll: one bundle radius PER FIBER (1 x nFibers).  A scalar gives
% every fiber the same radius; a vector is taken verbatim, one r_f per fiber.
if isscalar(radfib)
    radfibAll = radfib * ones(1, nFibers);
else
    if numel(radfib) ~= nFibers
        error('ParallelFiber:radfibSize', ...
              'radfib must be a scalar or a vector with nFibers = %d elements (got %d).', ...
              nFibers, numel(radfib));
    end
    radfibAll = reshape(radfib, 1, nFibers);  % per-fiber bundle radius, as given
end
% Reject NaN/Inf explicitly: NaN <= 0 is false in MATLAB, so a NaN radius would
% slip past the positivity test and silently poison duFull (and every figure)
% with NaN, while an infinite radius would silently zero the source.
if ~all(isfinite(radfibAll)) || any(radfibAll <= 0)
    error('ParallelFiber:radfibPositive', ...
          'radfib must be finite and strictly positive.');
end

% Extracellular potential amplification factor, one per fiber:
%   Z_e = 1 / (rho_f * g^2 * r_f^2).
% The fiber volume fraction rho_f and the axon-to-fiber diameter ratio (g-ratio) g
% are both fixed at 0.8, matching the fitted g-ratio of Schmidt et al. (2021).
rho_f  = 0.8;                                        % fiber volume fraction
gRatio = 0.8;                                        % axon-to-fiber diameter ratio
ZeAll  = (pi * rho_f * gRatio *gRatio).* radfibAll.*radfibAll;     % 1 x nFibers

% yAdvance -> yAdvanceAll: one advance PER FIBER (1 x nFibers).  A scalar keeps
% the original cumulative stagger ((f-1)*yAdvance); a vector is taken verbatim as
% each fiber's own advance, so fibers can be placed independently.
if isscalar(yAdvance)
    yAdvanceAll = (0:nFibers-1) * yAdvance;      % uniform stagger (back-compatible)
else
    if numel(yAdvance) ~= nFibers
        error('ParallelFiber:yAdvanceSize', ...
              'yAdvance must be a scalar or a vector with nFibers = %d elements (got %d).', ...
              nFibers, numel(yAdvance));
    end
    yAdvanceAll = reshape(yAdvance, 1, nFibers); % per-fiber advance, as given
end

% --- Domain (widened in x to hold both fibers) ---
% The y-extent is NOT fixed here: ymax is set from the fiber length and the
% advances once those are known (below), so every node of every fiber lies
% inside the box whatever nNodes and yAdvance are.
xmin = 0.65; xmax = 0.85;          % x-extent
ymin = 0.01;                       % bottom of the box (ymax follows the fibers): y0base - yMargin,
                                   % i.e. the SAME 0.04 clearance below the bottom cap as above the
                                   % top cap.  With ymin = 0 (clearance 0.05 vs 0.04) the two Neumann
                                   % walls sat at different distances from nodes 1 and 7, and a
                                   % counter-propagating pair [k, 8-k] -- mirror images of each other
                                   % -- read differently by up to 0.8 % (raw) / 0.1 % (normalised).

% --- Myelinated fiber: nodes of Ranvier separated by myelin internodes ---
% The fiber is node-capped: it begins and ends with a node, with myelin
% internodes strictly between consecutive nodes (a node at each end).
% A node is a square (nodeSize x nodeSize); myelin internodes are long.
nodeSize  = 0.01;               % node side (the node is a square)
fiberW    = nodeSize;           % fiber width (x-extent) = node side
nodeLen   = nodeSize;           % node length along the fiber (= width => square)
myelinLen = 0.20;               % length of a myelin internode
nNodes    = 7;                  % number of nodes per fiber

% activeNode -> one node index PER FIBER (1 x nFibers), each in 1..nNodes.
if isscalar(activeNode)
    activeNode = activeNode * ones(1, nFibers);
elseif numel(activeNode) ~= nFibers
    error('ParallelFiber:activeNodeSize', ...
          'activeNode must be a scalar or a vector with nFibers = %d elements (got %d).', ...
          nFibers, numel(activeNode));
else
    activeNode = reshape(activeNode, 1, nFibers);
end
if ~isnumeric(activeNode) || any(activeNode ~= round(activeNode)) || ...
        any(activeNode < 1) || any(activeNode > nNodes)
    error('ParallelFiber:activeNodeRange', ...
          'activeNode must be an integer in 1..nNodes = %d (got %s).', nNodes, mat2str(activeNode));
end

% Height follows from the pattern: nNodes nodes + (nNodes-1) internodes.
fiberH = nNodes*nodeLen + (nNodes-1)*myelinLen;

% --- Two parallel fibers, symmetric about the domain centre ---
% Each fiber is advanced in +y by its OWN yAdvanceAll(f), so the fibers can be
% MISALIGNED (staggered) along the fiber axis; all-zero leaves them aligned.
fiberSep = 0.015;                           % centre-to-centre x separation
xcAll    = (xmin+xmax)/2 + fiberSep*((1:nFibers) - (nFibers+1)/2);  % fiber centres (x)
x0All    = xcAll - fiberW/2;               % lower-left x of each fiber
y0base   = 0.05;                           % common base lower edge (y)
y0All    = y0base + yAdvanceAll;           % lower edge (y) per fiber
% ycAll (each fiber's active-node y-centre) follows y0All, so it is set below,
% once nodeCrel is known.

% y-extent FROM THE FIBERS: the top cap of the highest fiber plus the margin the
% original 3-node box had above its top cap (0.48 -> 0.52), so a longer fiber
% (nNodes) or a large advance never leaves nodes outside the domain.  (With
% ymax hard-coded, a node above the box was silently never solved for: its
% reference integral came out 0 and every ratio of that fiber NaN.)  The
% margins below and above the caps are then the same 0.04-0.05 as before, so
% a cap-node dipole sees the Neumann wall at the same distance in every run.
yMargin = 0.04;                                       % clearance above the top cap
ymax    = y0base + max(yAdvanceAll) + fiberH + yMargin;

h  = 0.001;                     % grid spacing (matches the 1D dx)
xv = (xmin:h:xmax)';            % grid coordinates along x
yv = (ymin:h:ymax)';            % grid coordinates along y
[X, Y] = meshgrid(xv, yv);      % 2D coordinate arrays (size numel(yv) x numel(xv))

% Build segments from the bottom up: node, (myelin, node) repeated.  The pattern
% is built ONCE relative to a fiber's lower edge (y = 0); each fiber's absolute
% segments are segYrel shifted up by its own y0All(f), so a non-zero yAdvance
% staggers the fibers in y.
% Label convention matches the 1D file: +1 = node, -1 = myelin.
nSeg     = 2*nNodes - 1;        % nNodes nodes + (nNodes-1) internodes
segYrel  = zeros(nSeg, 2);      % [y_bottom y_top] per segment, relative to y0
segLabel = zeros(nSeg, 1);      % +1 node, -1 myelin
y = 0;
segYrel(1,:) = [y, y + nodeLen];       % bottom node (end cap)
segLabel(1)  = 1;
y = y + nodeLen;
idx = 2;
for k = 2:nNodes
    segYrel(idx,:) = [y, y + myelinLen];   % myelin internode
    segLabel(idx)  = -1;
    y = y + myelinLen;
    idx = idx + 1;
    segYrel(idx,:) = [y, y + nodeLen];     % node (square)
    segLabel(idx)  = 1;
    y = y + nodeLen;
    idx = idx + 1;
end
nodeSegIdx = find(segLabel == 1);          % segment indices of the nodes (nNodes x 1)
actSeg     = nodeSegIdx(activeNode);        % segment index of each fiber's ACTIVE node (1 x nFibers)
nodeCrel   = mean(segYrel(segLabel == 1, :), 2);   % node y-centres, relative to y0 (nNodes x 1)
% Active-node y-centre PER FIBER: it rides with each fiber's own advance via
% y0All, so a staggered fiber's node mask (nodeMaskF below) tracks its real node.
% (Previously hard-coded to 0.265 = y0base + nodeCrel(2), i.e. the zero-advance
% centre of the second node, which put the mask on myelin for any advanced fiber.)
actSeg     = reshape(actSeg, 1, nFibers);
ycAll      = y0All + reshape(nodeCrel(activeNode), 1, nFibers);   % 1 x nFibers

% Draw the domain with both fibers (nodes red, myelin blue)
nodeClr   = [0.85 0.10 0.10];
myelinClr = [0.20 0.40 0.90];
if ~isRef                       % reference mode: no figures
figure(1); clf; hold on
plot([xmin xmax xmax xmin xmin], [ymin ymin ymax ymax ymin], 'k-')
for f = 1:nFibers
    for k = 1:numel(segLabel)
        yb = segYrel(k,1) + y0All(f);  yt = segYrel(k,2) + y0All(f);
        if segLabel(k) == 1, clr = nodeClr; else, clr = myelinClr; end
        patch([x0All(f) x0All(f)+fiberW x0All(f)+fiberW x0All(f)], ...
              [yb yb yt yt], clr, 'EdgeColor', 'none')
    end
end
axis equal
axis([xmin xmax ymin ymax])
xlabel('x'); ylabel('y')
title('ParallelFiber: myelinated fibers')
end


% --- duFull: a single-lobe dipole on the ACTIVE node of EACH fiber -----------
% The revised CreateDipoleSource builds a SINGLE antisymmetric
% derivative-of-Gaussian lobe whose +/- zero-crossing IS its centre
% yc = y1 + dlobe (negative below yc, positive above).  Placing that centre on a
% node centre puts the dipole on the node -- set y1 = ycN - dlobe (no two-lobe
% fzero solve needed) -- then SUM the masked, charge-neutral sources (each mask
% is confined to its own fiber, so the sum has one dipole per fiber).  Because
% yAdvance can stagger the fibers in y (and activeNode can differ per fiber),
% each fiber's active-node centre differs, so y1 is computed PER FIBER.
dlobe = 0.349 - 0.300;                     % lobe-centre -> y1 offset (matches CreateDipoleSource)

% Fine display mesh (10x finer than h, as in NeuralDipole2D.m)
hPlot = 0.0005;
xg = (xmin:hPlot:xmax)';
yg = (ymin:hPlot:ymax)';
[XG, YG] = meshgrid(xg, yg);

% Sum a dipole on the active node of each fiber, each scaled by its OWN
% amplification factor ZeAll(f).  Every CreateDipoleSource return is masked to its
% own fiber's node (zero elsewhere), so scaling before the sum applies each Z_e to
% exactly one dipole; the scaling is a positive scalar, so it preserves each
% dipole's charge neutrality.  (Negate a term, e.g. -ZeAll(f)*CreateDipoleSource(...),
% to make two fibers an opposing pair.)
duFull = zeros(numel(yg), numel(xg));
y1All  = zeros(1, nFibers);
for f = 1:nFibers
    ycN = ycAll(f);                        % fiber f's active-node centre (y)
    y1All(f) = ycN - dlobe;                % lobe centre y1+dlobe = ycN
    % Propagation direction: +1 keeps the dipole along +y; -1 rotates it 180 deg
    % about the node centre (theta = pi) so the +/- lobes swap sides -> -y wave.
    thetaf = (propDir(f) < 0) * pi;
    duFull = duFull + ZeAll(f) * CreateDipoleSource(xcAll(f), y1All(f), xg, yg, thetaf, [], [], peakRatio);
end

if ~isRef                       % reference mode: skip outlines + figure 2
% --- Outlines / markers for all fibers (NaN-separated polylines, drawn once) ---
boxX = []; boxY = [];          % active-node outlines (one box per fiber)
fibX = []; fibY = [];          % full-fiber boundaries (one box per fiber)
markX = []; markY = [];        % nodes of Ranvier (all nodes, both fibers)
for f = 1:nFibers
    nb = segYrel(actSeg(f),1) + y0All(f);  nt = segYrel(actSeg(f),2) + y0All(f);
    boxX = [boxX, x0All(f), x0All(f)+fiberW, x0All(f)+fiberW, x0All(f), x0All(f), NaN];
    boxY = [boxY, nb, nb, nt, nt, nb, NaN];
    fb = y0All(f);  ft = y0All(f) + fiberH;
    fibX = [fibX, x0All(f), x0All(f)+fiberW, x0All(f)+fiberW, x0All(f), x0All(f), NaN];
    fibY = [fibY, fb, fb, ft, ft, fb, NaN];
    markX = [markX; xcAll(f)*ones(nNodes,1)];
    markY = [markY; nodeCrel + y0All(f)];
end

% --- Myelin-sheath / node outlines for all fibers (NaN-separated closed
% rectangles, in the style of plot_phie_closed.m: the myelin-sheath internodes
% are outlined in blue and the nodes of Ranvier in red).  Every segment of every
% fiber is outlined; the long internodes are clipped to the (zoomed) axes on the
% local-field figures 12 and 14. ---
myeX   = []; myeY   = [];       % myelin-sheath internode outlines (all fibers)
nodeOX = []; nodeOY = [];       % node-of-Ranvier outlines (all fibers)
for f = 1:nFibers
    for s = 1:numel(segLabel)
        yb = segYrel(s,1) + y0All(f);  yt = segYrel(s,2) + y0All(f);
        rx = [x0All(f), x0All(f)+fiberW, x0All(f)+fiberW, x0All(f), x0All(f), NaN];
        ry = [yb, yb, yt, yt, yb, NaN];
        if segLabel(s) == 1
            nodeOX = [nodeOX, rx];  nodeOY = [nodeOY, ry];
        else
            myeX = [myeX, rx];  myeY = [myeY, ry];
        end
    end
end

% --- Plot duFull (zoom on the active nodes; they are tiny vs. the domain) ---
t   = linspace(0, 1, 256)';
bwr = [min(2*t,1), 1-abs(2*t-1), min(2*(1-t),1)];   % blue-white-red diverging
cmaxG = max(abs(duFull(:)));
nodeBot = segYrel(actSeg,1).' + y0All;     % each fiber's active-node bottom (1 x nFibers)
nodeTop = segYrel(actSeg,2).' + y0All;     % each fiber's active-node top
zx = [min(x0All) - 3*fiberW, max(x0All) + fiberW + 3*fiberW];
zy = [min(nodeBot) - 0.02, max(nodeTop) + 0.02];
iz = xg >= zx(1) & xg <= zx(2);
jz = yg >= zy(1) & yg <= zy(2);

figure(2); clf
subplot(1,2,1)                                      % 2D map
pcolor(XG(jz,iz), YG(jz,iz), duFull(jz,iz)); shading interp
colormap(bwr); if cmaxG > 0, caxis([-cmaxG cmaxG]); end
colorbar; hold on
plot(boxX, boxY, 'k-')                              % both second-node outlines
axis equal; axis([zx zy])
xlabel('x'); ylabel('y')
title('duFull (zoom on active nodes)')

subplot(1,2,2)                                      % 3D surface
surf(XG(jz,iz), YG(jz,iz), duFull(jz,iz)); shading interp
colormap(bwr); if cmaxG > 0, caxis([-cmaxG cmaxG]); end
colorbar; axis tight; view(3)
xlabel('x'); ylabel('y'); zlabel('duFull')
title('duFull (3D, zoom on second nodes)')
end


% --- Figure 3: Poisson solution with duFull as the forcing function ---------
% Solve  -(U_xx + U_yy) = duFull  on the full domain with homogeneous Neumann
% boundaries, using the spectral fast-diagonalization solver SolvePoissonFDM_N
% (GLL tensor-product grid).  duFull is the two-dipole current source, so the
% solution U is the resulting (extracellular) potential field.  Each dipole is
% charge-neutral, so the summed source has sum(duFull) ~ 0 and the pure-Neumann
% solvability condition holds; the solver pins the constant mode, returning the
% unique mean-zero potential.  (Construction follows SingleFiber.m / NeuralDipole2D.m.)
% (SolvePoissonFDM_N and its helpers sit next to this file, in hinec/tool/cdk2d.)

% Scale the spectral order with the domain length so the GLL node spacing near
% the dipole (~ L/Nord) stays roughly constant -- the +/- lobes then stay equally
% resolved at any box size, instead of degrading (toward a monopole) as the box
% grows at fixed Nord.  A single order serves both axes, so size it from the
% LARGER side; nodesPerLen reproduces Nord = 216 on the reference Ly = 0.52 box.
% (Cost grows with the domain: the dense eigensolve in SolvePoissonFDM_N is
%  O(Nord^3), so very large domains take noticeably longer.)
Lxdom = xmax - xmin;  Lydom = ymax - ymin;
% nodesPerLen (now an argument; default 512/0.52 ~ 985 per unit length) sets the
% resolution; ConvergeEAF.m sweeps it to check the EAF's convergence.
Nord = max(32, round(nodesPerLen * max(Lxdom, Lydom)));  % spectral order of the solve
[~,~,~,~,zP,~] = semhat(Nord);
xf = xmin + (xmax - xmin)*(zP + 1)/2;          % 1D GLL grid on [xmin,xmax]
yf = ymin + (ymax - ymin)*(zP + 1)/2;          % 1D GLL grid on [ymin,ymax]
xIv = xf;  yIv = yf;                            % all GLL nodes (Neumann: no restriction)
[XI, YI] = ndgrid(xIv, yIv);                    % full node grid (solver convention)

[~,~,~,~,~, wg] = semhat(Nord);
Bdx  = (xmax - xmin)/2 * wg;                     % GLL mass diagonal, x
Bdy  = (ymax - ymin)/2 * wg;                     % GLL mass diagonal, y

if ~directSrc
% Project duFull onto the GLL grid with CLOUD-IN-CELL (linear) deposition: split
% each fine point's contribution between its two bracketing nodes.  This conserves
% the first MOMENT, so the +/- lobes stay on separate nodes straddling each node
% centre -- the solution stays a pair of dipoles, not monopoles.
ax = discretize(xg, xIv);  okx = ~isnan(ax);   % bracketing node index (interior)
wx = (xg(okx) - xIv(ax(okx))) ./ (xIv(ax(okx)+1) - xIv(ax(okx)));
Px = sparse([ax(okx); ax(okx)+1], [find(okx); find(okx)], [1-wx; wx], ...
            numel(xIv), numel(xg));            % nxi x Nfx linear weights
ay = discretize(yg, yIv);  oky = ~isnan(ay);
wy = (yg(oky) - yIv(ay(oky))) ./ (yIv(ay(oky)+1) - yIv(ay(oky)));
Py = sparse([ay(oky); ay(oky)+1], [find(oky); find(oky)], [1-wy; wy], ...
            numel(yIv), numel(yg));            % nyi x Nfy linear weights
srcLoad = hPlot*hPlot * (Px * duFull' * Py');   % integrated load, (x,y)-indexed

% Convert the integrated load to the nodal values the solver expects (B2*F*B1').
% Use the GLL mass diagonal of EACH axis (length Lx for x, Ly for y).  Using the
% x-length for both -- as before -- left an erroneous Ly/Lx factor that scaled the
% recovered source (and Upois) by ~1/Lx, i.e. the solution changed with the box
% size.  srcLoad is (x,y)-indexed, so divide rows by Bdx and columns by Bdy.
Fdip = srcLoad ./ (Bdx * Bdy');

else
% DIRECT PROJECTION: Galerkin load of the ANALYTIC source against the true GLL
% Lagrange basis, integrated on a fine LOCAL trapezoid grid over each fiber's
% node box (the masked source is zero elsewhere).  NOTE plain collocation --
% evaluating the analytic dipole at the GLL nodes -- is NOT used: the interior
% GLL spacing is comparable to the lobe width c ~ 0.004, so point sampling
% ALIASES badly (at coarse Nord the node can fall between grid points entirely).
% Deposition-free AND alias-free requires projecting, not sampling.  This is the
% accurate version of the CIC pipeline: same load/mass structure, with the exact
% basis functions in place of the linear hats and the exact source in place of
% the fine-grid samples.
% The source is used UNMASKED here (hardMask = false): the hard node mask cuts
% the field at ~37-65% of peak, and that discontinuity makes the spectral
% solution ring -- the residual resolution-jitter of the net EAF.  The paper's
% Eq. (Gauss2D) has no mask, and the smooth field decays to ~1e-4 of peak within
% two node widths, so the quadrature box is the node square widened by one node
% width per side, which captures the tails to rounding.
Nq   = 720;                                    % fine local quadrature per box side
pad  = fiberW;                                 % one node width of tail per side
load = zeros(numel(xIv), numel(yIv));          % (x,y)-indexed Galerkin load
for f = 1:nFibers
    thetaf = (propDir(f) < 0) * pi;
    ynodef = y1All(f) + dlobe;                 % node centre = lobe centre
    xa = xcAll(f) - fiberW/2 - pad;   xe = xcAll(f) + fiberW/2 + pad;
    nb = ynodef   - fiberW/2 - pad;   nt = ynodef   + fiberW/2 + pad;
    xq = linspace(xa, xe, Nq)';  yq = linspace(nb, nt, Nq)';
    Sq = ZeAll(f) * CreateDipoleSource(xcAll(f), y1All(f), xq, yq, thetaf, [], false, peakRatio);  % (yq,xq)
    wxq = (xe-xa)/(Nq-1) * ones(Nq,1);  wxq([1 end]) = wxq([1 end])/2;  % trapezoid
    wyq = (nt-nb)/(Nq-1) * ones(Nq,1);  wyq([1 end]) = wyq([1 end])/2;
    Jxq = lagmat(xIv, xq);                     % Nq x (Nord+1): l_i(xq)
    Jyq = lagmat(yIv, yq);
    load = load + Jxq' * ((wxq .* Sq') .* wyq') * Jyq;
end
Fdip = load ./ (Bdx * Bdy');                   % lumped-mass nodal values

% RE-NEUTRALIZE WITH QUADRATURE WEIGHTS: enforce the pure-Neumann solvability
% condition on the projected source (the local trapezoid balance inside
% CreateDipoleSource is not exactly the GLL-weighted integral).
W2 = Bdx * Bdy';                               % GLL quadrature weights, (x,y)
Qp =  sum(W2(:) .* max(Fdip(:), 0));
Qn = -sum(W2(:) .* min(Fdip(:), 0));
if Qp > 0
    Fdip(Fdip > 0) = Fdip(Fdip > 0) * (Qn / Qp);
end
end

% Solve the Poisson problem; zero-flux (Neumann) on the domain boundary
Upois = SolvePoissonFDM_N(xf, yf, -Fdip);

% --- Figure 4: Laplacian of Upois (recovers the dipole source) --------------
% The solver enforces -(U_xx + U_yy) = -Fdip, so U_xx + U_yy = Fdip: the
% Laplacian of Upois recovers the two-dipole forcing duFull.  Compute it with
% the GLL 2nd-derivative Dh^2, scaled SEPARATELY in x and y (the domain is NOT
% square, so a single x-scaling would distort U_yy by (Ly/Lx)^2).  Upois is the
% full Neumann field (all N+1 nodes, no boundary to embed).
[~,~,~,Dh,~,~] = semhat(Nord);
D2x = (2/(xmax - xmin))^2 * (Dh*Dh);            % d^2/dx^2 on [xmin,xmax]
D2y = (2/(ymax - ymin))^2 * (Dh*Dh);            % d^2/dy^2 on [ymin,ymax]
LapU = 0.0*D2x*Upois + Upois*D2y';                   % U_xx + U_yy on the full GLL grid
                                                 % (Upois is (x,y)-indexed, rows=x)
LapUfull = LapU;      % full-domain Laplacian (kept UN-masked) for the figure 13 map

% Keep LapU only on the nodes: the current sources live on the active membrane
% (the node squares of BOTH fibers), so zero the recovered Laplacian everywhere
% outside the nodes -- on the myelin internodes and the extracellular space.
% (Mirrors duFull's node masks; also trims the spectral ringing off the nodes.)
nodeMaskI = false(size(XI));
for f = 1:nFibers
    inFiberXI = (XI >= x0All(f)) & (XI <= x0All(f) + fiberW);
    for s = find(segLabel == 1).'                % node segments
        yb = segYrel(s,1) + y0All(f);  yt = segYrel(s,2) + y0All(f);
        nodeMaskI = nodeMaskI | (inFiberXI & YI >= yb & YI <= yt);
    end
end
LapU(~nodeMaskI) = 0;

% Per-node Laplacian extrema (one pair per fiber); symmetric colour limit.
% nodeVals is a full-grid copy of LapU that keeps values ONLY inside each
% fiber's square node (side fiberW centred at ycAll); NaN elsewhere so pcolor
% leaves everything outside the nodes blank.
lmin = zeros(1, nFibers);  lmax = zeros(1, nFibers);
nodeVals = nan(size(LapU));
for f = 1:nFibers
    colVals = LapU((XI >= x0All(f)) & (XI <= x0All(f) + fiberW));
    nodeMaskF = (XI >= x0All(f)) & (XI <= x0All(f) + fiberW) & ...
                (YI >= ycAll(f) - fiberW/2) & (YI <= ycAll(f) + fiberW/2);
    nodeVals(nodeMaskF) = LapU(nodeMaskF);
    lmin(f) = min(colVals);    % negative peak (lower half of fiber f's node)
    lmax(f) = max(colVals);    % positive peak (upper half of fiber f's node)
end
lcax = max(abs(LapU(:)));     % symmetric colour-axis limit (white = 0)

minnode = min(nodeVals(:));
maxnode = max(nodeVals(:));

% Integrate the negative and positive parts of nodeVals separately with GLL
% quadrature: weight Bdx(i)*Bdy(j) per node (nodeVals is (x,y)-indexed, rows=x).
% For charge-neutral dipoles the two integrals should cancel: intPos ~ -intNeg.
W2   = Bdx * Bdy';                            % 2D GLL quadrature weights
vals = nodeVals;  vals(isnan(vals)) = 0;      % outside the nodes: no contribution
intNeg = sum(sum(W2 .* min(vals, 0))) ;        % integral of the negative values
intPos = sum(sum(W2 .* max(vals, 0))) ;        % integral of the positive values

% Integral of the negative/positive parts on the ACTIVE node of EACH fiber
% (activeNode(f), default the second) -- ONE value per fiber (columns).  The
% active node's square box is
% [x0All(f), x0All(f)+fiberW] x [segYrel(actSeg(f),:)+y0All(f)].
%
% GRID-INDEPENDENT integration.  The previous version masked LapU with hard box
% edges on the (non-uniform) GLL grid and summed with the GLL weights W2.  For a
% node that MOVES with yAdvance that made intNegNode jitter: as the box slides,
% GLL nodes cross the hard mask edge in/out and the sharp +/- lobes are sampled
% at different sub-grid offsets, so the integral wobbled by a few percent with no
% physical cause.  Instead, resample the recovered Laplacian (LapUfull, taken
% BEFORE the node mask) onto a FIXED uniform Nq x Nq sub-grid tied to each node
% box and integrate with the trapezoidal rule.  Every box is then sampled
% identically (same count, same relative offsets) and the integration domain
% varies continuously with the box, so intNegNode is a smooth function of
% yAdvance and no longer depends on the box-vs-grid alignment.
Fintp = griddedInterpolant({xIv, yIv}, LapUfull, 'makima', 'none');  % LapUfull is (x,y)-indexed on the GLL grid
Nq    = 201;                                  % fixed samples per box side
intNegNode = zeros(1, nFibers);               % negative-part integral, per fiber
intPosNode = zeros(1, nFibers);               % positive-part integral, per fiber
intNode    = zeros(1, nFibers);
for f = 1:nFibers
    xa = x0All(f);                          xe = x0All(f) + fiberW;
    yb = segYrel(actSeg(f),1) + y0All(f);   yt = segYrel(actSeg(f),2) + y0All(f);
    xq = linspace(xa, xe, Nq);
    yq = linspace(yb, yt, Nq);
    [XQ, YQ] = ndgrid(xq, yq);
    LQ = Fintp(XQ, YQ);                        % recovered Laplacian on the fixed box grid
    % ISOLATED SYMMETRIC FIBER: the true field is exactly antisymmetric about
    % the node centre, so any symmetric component of LQ on the (node-centred)
    % box grid is pure numerical error -- deposition/mask noise in the CIC path,
    % interpolation and quadrature residue in general (~0.7% of a lobe at the
    % defaults).  Discard it by antisymmetrizing along y (the box grid is
    % uniform and centred on the node, so the reflection is an exact index
    % flip).  EAF^+ = -EAF^- then holds by construction and the single fiber's
    % net EAF is IDENTICALLY ZERO, not a resolution-dependent residue.  Only
    % valid for ONE fiber with a symmetric source: a neighbour's field over the
    % node has a genuine symmetric part, which is the interaction itself.
    if nFibers == 1 && peakRatio == 1
        LQ = (LQ - fliplr(LQ)) / 2;            % antisymmetric part about the node centre
    end
    wx = (xe - xa)/(Nq-1) * ones(Nq,1);  wx([1 end]) = wx([1 end])/2;   % trapezoid weights, x
    wy = (yt - yb)/(Nq-1) * ones(Nq,1);  wy([1 end]) = wy([1 end])/2;   % trapezoid weights, y
    Wq = wx * wy';
    intNegNode(f) = sum(sum(Wq .* min(LQ, 0)));
    lapMinNode(f) = min(LQ(:));                % most negative density on the node
    lapMaxNode(f) = max(LQ(:));                %   (its mirror, for a reversed fiber)
    if nFibers == 1 && peakRatio == 1
        intPosNode(f) = -intNegNode(f);        % exact, by the enforced antisymmetry
    else
        intPosNode(f) = sum(sum(Wq .* max(LQ, 0)));
    end
    intNode(f)    = intNegNode(f) + intPosNode(f);
end
                                      % total integral (neg + pos), active node of each fiber

% Reference mode: hand back the RAW single-fiber node integrals now, before any
% of the remaining figures/reports (the caller is the normalization step below).
% In reference mode the 4th output carries only the isolated fiber's peak
% densities (most negative / most positive Laplacian on its active node), the
% reference for figure 5's max(EAF)_r label; the axial profiles are not built.
axial = struct('lapMinNode', lapMinNode, 'lapMaxNode', lapMaxNode);
EAFr  = [];                     % 3rd output: undefined in reference mode
if isRef, return; end

% --- Single-fiber references (per distinct radfib AND active node) ------------
% Re-run this function in reference mode -- ONE isolated fiber (nFibers = 1, no
% advance, forward propagation) -- once per DISTINCT (radfib, activeNode) pair,
% to get the isolated fiber's active-node integrals ON THE SAME NODE.  Used
% twice below: figure 5's EAF labels ALSO report each lobe integral divided by
% its single-fiber value, and the RETURNED intNegNode/intPosNode are normalized
% by it at the very end.  Each reference is a full spectral solve, so this adds
% one solve per distinct pair (a scalar radfib with one activeNode costs one).
refKey  = [radfibAll; activeNode].';         % nFibers x 2: (r_f, node) per fiber
[keyU, ~, iU] = unique(refKey, 'rows');      % distinct pairs (sorted by r_f, then node)
rU      = keyU(:,1).';                       % distinct radii of the pairs (1 x nU)
aU      = keyU(:,2).';                       % active node of each pair (1 x nU)
iU      = reshape(iU, 1, nFibers);           % each fiber's reference index
negRefU = zeros(size(rU));                   % isolated-fiber negative-part integral
posRefU = zeros(size(rU));                   % isolated-fiber positive-part integral
pkRefU  = zeros(size(rU));                   % isolated-fiber peak density max(EAF)_1F
for k = 1:numel(rU)
    % Reference by SELF-CALL (was PotentialDipole2D): the reference must be
    % solved with the same source shape (peakRatio), the same active node and
    % the same pipeline as the run it normalizes, or the ratios silently mix
    % solvers.
    [negRefU(k), posRefU(k), ~, refPk] = cdk2d(1, 0, 1, aU(k), rU(k), true, nodesPerLen, directSrc, peakRatio);
    pkRefU(k) = refPk.lapMinNode(1);         % most negative density of the isolated fiber
end
negRefAll = negRefU(iU);                     % per-fiber references (1 x nFibers)
posRefAll = posRefU(iU);
pkRefAll  = pkRefU(iU);

% NET node integral and its PERCENT deviation from the single-fiber value:
%   EAF   = EAF^- + EAF^+   (per fiber, raw: intNegNode + intPosNode = intNode,
%                            the residual of the two nearly cancelling lobes)
%   EAF1F = single-fiber net integral at the same radfib -- IDENTICALLY ZERO
%           for the symmetric source (peakRatio = 1), by the enforced
%           antisymmetry of the isolated fiber's node integration above
%   EAFr  = 100*(EAF - EAF1F)./|EAF^-_{1F}|   (percent OF THE LOBE MAGNITUDE;
%                            0 for a fiber unchanged by its neighbours).  The
%                            old percent-of-EAF1F normalization is undefined
%                            now that the symmetric reference net is an exact
%                            null (and was ill-conditioned before: it divided
%                            by the residual of two cancelling lobes, so its
%                            size AND sign were set by numerical noise).
EAF   = intNegNode                             % net integral, per fiber (1 x nFibers)
EAF1F = negRefAll; EAF1F = propDir .*EAF1F               % single-fiber net integral, per fiber
EAFr  = 100 .* (EAF - EAF1F) ./ abs(negRefAll)   % net deviation, % of lobe (third output)

% Tight zoom on the active (second) nodes for the Laplacian panels.  Centre the
% window on the fibre positions (xcAll) and span ALL fibres' (possibly staggered)
% second nodes in y, so it tracks the nodes for any nFibers / fiberSep / yAdvance.
zxN = [min(xcAll) - 2*fiberW, max(xcAll) + 2*fiberW];      % node-zoom x
zyN = [min(nodeBot) - 0.01, max(nodeTop) + 0.01];          % node-zoom y (staggered)

umax = max(abs(Upois(:)));

% --- Standalone full-size versions of the three panels (figures 3-5) ----------
% Close any leftover 3-6 windows first: figure(n) reuses an existing window
% wherever it sits on screen, so stale windows from earlier runs come up in an
% arbitrary order.  Recreating them fresh guarantees they appear as 3, 4, 5, 6.
for fignum = [3 4 5 6]
    if ishandle(fignum), close(fignum); end
end
figure(3); clf                             % Poisson solution (full domain)
% pcolor(XI, YI, LapU); shading interp
% colormap(bwr); if umax > 0, caxis([-umax umax]); end
% colorbar; hold on
% if umax > 0, contour(XI, YI, Upois, linspace(-umax, umax, 30), 'k'); end
% plot(boxX, boxY, 'k-')                          % active (second) node outlines
% plot(fibX, fibY, 'g-', 'LineWidth', 1.5)        % neural fiber boundaries
% plot(markX, markY, 's', ...                     % nodes of Ranvier (both fibers)
%      'MarkerFaceColor', nodeClr, 'MarkerEdgeColor', 'k', 'MarkerSize', 6)
% axis equal; axis([xmin xmax ymin ymax])
% xlabel('x'); ylabel('y')
pcolor(XI, YI, Upois); shading interp; hold on
colormap(bwr); if umax > 0, caxis([-umax umax]); end
colorbar
if umax > 0, contour(XI, YI, Upois, linspace(-umax, umax, 30), 'k'); end
plot(boxX, boxY, 'k-')                          % active (second) node outlines
plot(fibX, fibY, 'g-', 'LineWidth', 1.5)        % neural fiber boundaries
plot(markX, markY, 's', ...                     % nodes of Ranvier (both fibers)
    'MarkerFaceColor', nodeClr, 'MarkerEdgeColor', 'k', 'MarkerSize', 6)
axis equal; axis([xmin xmax ymin ymax])
xlabel('x'); ylabel('y')
%title('Poisson solution:  -(U_{xx} + U_{yy}) = duFull')

figure(4)                             % duFull (colour) + Upois contours (local)
pcolor(XG(jz,iz), YG(jz,iz), duFull(jz,iz)); shading interp; hold on
colormap(bwr); if cmaxG > 0, caxis([-cmaxG cmaxG]); end
colorbar
% Signed equipotentials: red (solid) where Upois > 0, blue (dashed) where < 0.
if umax > 0, signed_contour(XI, YI, Upois, linspace(-umax, umax, 30)); end
plot(myeX,   myeY,   '-', 'Color', myelinClr, 'LineWidth', 2)   % myelin sheath (blue)
plot(nodeOX, nodeOY, '-', 'Color', nodeClr,   'LineWidth', 2)   % nodes of Ranvier (red)
axis equal; axis([zx zy])
xlabel('x'); ylabel('y')

figure(5)                             % Laplacian of Upois (contour, tight myelin zoom)
% Plot the FULL-domain Laplacian (LapUfull, kept before the node mask), so the
% field is shown everywhere -- not restrained to the node squares -- then MAGNIFY
% the view to a tight window straddling the active node and its flanking myelin.
% LapUfull lives on the GLL grid (XI, YI = ndgrid(xIv, yIv)); use the whole grid
% and clip via the axes.
% Bracket the window with BOTH the lowest and highest second node (min/max over
% the per-fiber advances), matching how zy (fig 2) and zyN (fig 3) are built.  A
% per-fiber yAdvance can move fibers DOWN as well as up, so a hard-coded lower
% edge would clip them -- and an all-negative advance would leave ymax < ymin and
% make axis() throw.
zbox13 = [0.73 0.77, min(nodeBot) - 0.008, max(nodeTop) + 0.005];  % [xmin xmax ymin ymax]; extra room below for the EAF_r labels
lcaxF = max(abs(LapUfull(:)));         % symmetric colour-axis limit (white = 0)
pcolor(XI, YI, LapUfull); shading interp; hold on
colormap(bwr); if lcaxF > 0, caxis([-lcaxF lcaxF]); end
colorbar
% Signed contour of the recovered Laplacian: red (solid) where LapU > 0, blue
% (dashed) where < 0.  The near-zero levels trace the off-node field, so the
% structure stays visible even where the node peaks dominate the colour scale.
if lcaxF > 0, signed_contour(XI, YI, LapUfull, linspace(-lcaxF, lcaxF, 30)); end
plot(myeX,   myeY,   '-', 'Color', myelinClr, 'LineWidth', 2)   % myelin sheath (blue)
plot(nodeOX, nodeOY, '-', 'Color', nodeClr,   'LineWidth', 2)   % nodes of Ranvier (red)
axis equal; axis(zbox13)
xlabel('x'); ylabel('y')

% Label, per fiber, the negative- and positive-part integrals of LapU over its
% ACTIVE node -- intNegNode(f) and intPosNode(f), the two lobes that cancel
% (intNode ~ 0) for a charge-neutral dipole.  Only label fibers whose active
% node falls inside the magnified window; stack the labels above the node top.
inWin13 = (XI >= zbox13(1)) & (XI <= zbox13(2)) & (YI >= zbox13(3)) & (YI <= zbox13(4));
for f = 1:nFibers
    nb = segYrel(actSeg(f),1) + y0All(f);   nt = segYrel(actSeg(f),2) + y0All(f);
    nodeSel = (XI >= x0All(f)) & (XI <= x0All(f) + fiberW) & ...
              (YI >= nb) & (YI <= nt) & inWin13;   % this fiber's active node, in window
    if ~any(nodeSel(:)), continue; end
    % Two labels for this node, one per lobe.  For a FORWARD fiber the negative
    % lobe sits ABOVE the node centre and the positive lobe BELOW; a REVERSED fiber
    % (propDir < 0) is the top-bottom mirror image, so its positive lobe is ABOVE
    % and its negative lobe BELOW.  Place each label over its own lobe AND report
    % the mirror-symmetric value, so a counter-propagating pair reads as a clean
    % mirror: fiber 2's upper (positive) integral equals fiber 1's lower integral,
    % and fiber 2's lower (negative) integral equals fiber 1's upper integral.  The
    % reversal swaps the roles of intNegNode/intPosNode, so undo it with a sign
    % flip: for a reversed fiber Lap^-_e = -intPosNode (BELOW), Lap^+_e = -intNegNode
    % (ABOVE).
    % ONE label block per node, over the NEGATIVE lobe, all numbers plain
    % floats.  EAF is now DEFINED as the negative-part node integral (the
    % former EAF^-):
    %   EAF      = intNegNode(f)   (mV: LapU in mV/cm^2 x node area in cm^2)
    %   max(EAF) = the most negative Laplacian on the node -- the peak of the
    %              EAF density around the node's centre point (mV/cm^2),
    %              min(LQ) of the node box sampled for the integral.
    % The former second label (the NET integral EAF^- + EAF^+, or its percent
    % deviation) is dropped.  A reversed fiber is the top-bottom mirror image,
    % so its displayed neg (below) lobe reads -intPosNode and -max(LQ).
    % The block is broken over lines (symbol, then "= value") so it stays
    % within its own fiber's width; it HUGS the node border without crossing
    % it -- anchored gapLbl outside the border and growing AWAY from the node
    % ('bottom' alignment above it, 'top' below).
    % The two labels sit on OPPOSITE sides of the node: EAF over the negative
    % lobe (above the node for a forward fiber) and EAF_r on the other side,
    % anchored just under the node's bottom border, i.e. below the myelin slot
    % that flanks the node there (mirrored top-bottom for a reversed fiber).
    gapLbl = 0.0005;                 % tiny clearance off the node border
    if propDir(f) < 0
        rawNeg = -intPosNode(f);                  % displayed neg lobe of a reversed fiber
        pkNeg  = -lapMaxNode(f);                  % its peak density (mirrored)
        yNeg   = nb - gapLbl;  vaNeg = 'top';     % neg lobe below the node
        yPk    = nt + gapLbl;  vaPk  = 'bottom';  % EAF_r label above
    else
        rawNeg = intNegNode(f);
        pkNeg  = lapMinNode(f);
        yNeg   = nt + gapLbl;  vaNeg = 'bottom';  % neg lobe above the node
        yPk    = nb - 2*gapLbl;  vaPk  = 'top';     % EAF_r label below
    end
    % Top label: EAR (no unit printed), i.e. the NEGATED EAF (the negative-lobe node
    % integral rawNeg times -1, so it reads positive for a forward fiber).
    % Bottom label (where max(EAF) used to sit): EAR_r, the PERCENT
    % deviation of the lobe from the isolated single fiber at the same radfib,
    % shown as an ABSOLUTE value (0 = as isolated); the former EAF_r unsigned:
    %   EAR_r = |100*(EAF - EAF_1F)/|EAF_1F||   (%)
    % Both symbols are typeset upright (\mathrm) on the figure.
    % The peak density max(EAF) (pkNeg) is no longer printed on the figure.
    % Both labels use the LaTeX interpreter (the TeX one has no \mathcal), so
    % the percent sign on the value line must be escaped as \%.
    lblTop = {'$\mathrm{EAR}^-$', sprintf('= %.4g', -rawNeg)};
    pctNeg = 100 * abs(rawNeg) / abs(negRefAll(f));   % 100 % = same as single fiber
    lblBot = {'$\mathrm{EAR}_r^-$', ...
        [sprintf('= %.2f', pctNeg) ' \%']};
    text(xcAll(f), yNeg, lblTop, ...
         'HorizontalAlignment','center', 'VerticalAlignment',vaNeg, ...
         'Interpreter','latex', 'FontSize',25, 'Color','k', 'Clipping','off')
    text(xcAll(f), yPk, lblBot, ...
         'HorizontalAlignment','center', 'VerticalAlignment',vaPk, ...
         'Interpreter','latex', 'FontSize', 25, 'Color','k', 'Clipping','off')
end

% --- Axial profiles: LapUfull and Upois along each fiber's centre line --------
% Extract the recovered Laplacian AND the potential itself along the AXIS of
% every fiber -- the vertical line x = xcAll(f) running from the bottom of that
% fiber's FIRST node to the top of its LAST node.  This reads the axial
% distribution of LapUfull directly: a sharp -/+ dipole swing at the active
% (second) node and near-zero along the myelinated internodes.  The profiles are
% reported as text below: each fiber's extrema, then its third-node readings.
%
% Note the axial pair is a derivative relation: LapU is built with the x-term
% switched off (0.0*D2x above), so it is U_yy alone, and along this line the
% potential's peak lines up with the Laplacian's OPPOSITE-signed extremum, while
% the Laplacian's zero crossings mark the potential's inflections.
%
% Sample with griddedInterpolant on the GLL grid {xIv, yIv} -- Fintp is the same
% makima interpolant already used for the node integrals, and Uintp is its
% counterpart for Upois (both (x,y)-indexed).  The profiles are therefore
% grid-independent and every fiber is sampled identically, so a staggered or
% counter-propagating pair can be compared curve-to-curve without the sub-grid
% alignment wobble a raw nearest-node extraction would introduce.
Uintp  = griddedInterpolant({xIv, yIv}, Upois, 'makima', 'none');
Nline  = 4001;                          % samples along each fiber axis
yAx    = cell(1, nFibers);              % axial coordinate, per fiber
lapAx  = cell(1, nFibers);              % LapUfull on that axis, per fiber
upoAx  = cell(1, nFibers);              % Upois    on that axis, per fiber
for f = 1:nFibers
    % segYrel is relative to the fiber's own lower edge, so add that fiber's
    % y0All: segment 1 is the bottom node (end cap) and segment end the top node.
    % Clamp to the domain -- a large yAdvance can push a fiber past ymax, where
    % the interpolants (built with 'none' extrapolation) return NaN.
    yStart   = max(segYrel(1,1)   + y0All(f), ymin);
    yEnd     = min(segYrel(end,2) + y0All(f), ymax);
    yAx{f}   = linspace(yStart, yEnd, Nline).';
    xLine    = xcAll(f)*ones(Nline,1);
    lapAx{f} = Fintp(xLine, yAx{f});
    upoAx{f} = Uintp(xLine, yAx{f});
end

% Fourth output: the axial profiles themselves (per fiber), the fiber centres
% and every node's [bottom top] window, so a caller can plot the centre-line EAF
% density (LapUfull) and phi_e (Upois) -- figure 6 of PlotMisAlignedL1New.m.
axial = struct();
axial.y       = yAx;                     % axial coordinate, per fiber
axial.lap     = lapAx;                   % EAF density = Laplacian (U_yy) of phi_e
axial.phie    = upoAx;                   % phi_e on the axis
axial.xc      = xcAll;                   % fiber centre x
axial.nodeWin = cell(1, nFibers);        % nNodes x 2 [y_bottom y_top] per fiber
for f = 1:nFibers
    axial.nodeWin{f} = segYrel(nodeSegIdx, :) + y0All(f);
end
axial.activeNode = activeNode;           % nodeWin row that carries the dipole, per fiber (1 x nFibers)

% --- Figure 6: centre-line EAF density (solid) and phi_e (dashed), per fiber ---
% The axial profiles just sampled, drawn against y: the EAF density (LapUfull =
% U_yy of phi_e on the axis, whose active-node integral is the fiber's EAF) as
% SOLID lines on the left axis and phi_e as DASHED lines on the right axis, one
% colour per fiber.  Dotted verticals mark each fiber's ACTIVE (dipole) node
% window in that fiber's colour; the view spans +/- ax6Half about the active
% nodes, so a staggered set stays in frame.  (Coincident fibers -- the outer pair
% of a symmetric triple -- overdraw one another.)
ax6Half = 0.05;                              % half-width of the y window
fibRGB  = [0.00 0.45 0.74;                   % fiber 1 blue
           0.85 0.33 0.10;                   % fiber 2 orange
           0.00 0.62 0.45;                   % fiber 3 green
           0.49 0.18 0.56;                   % fiber 4 purple
           0.93 0.69 0.13];                  % fiber 5 yellow
figure(6); clf; set(gcf, 'Color', 'w')
yyaxis left; hold on
for f = 1:nFibers
    plot(yAx{f}, lapAx{f}, '-', 'Color', fibRGB(mod(f-1, size(fibRGB,1))+1, :), ...
         'LineWidth', 3, 'DisplayName', sprintf('fiber %d', f))
end
yline(0, 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off')
ylabel('$\nabla^2 \phi_e$', 'Interpreter', 'latex')
yyaxis right; hold on
for f = 1:nFibers
    plot(yAx{f}, upoAx{f}, '--', 'Color', fibRGB(mod(f-1, size(fibRGB,1))+1, :), ...
         'LineWidth', 3, 'HandleVisibility', 'off')
end
ylabel('$\phi_e$ (dashed)', 'Interpreter', 'latex')
yLo6 = inf;  yHi6 = -inf;
for f = 1:nFibers
    w = axial.nodeWin{f}(axial.activeNode(f), :);
    xline(w(1), ':', 'Color', fibRGB(mod(f-1, size(fibRGB,1))+1, :), ...
          'LineWidth', 1.5, 'HandleVisibility', 'off')
    xline(w(2), ':', 'Color', fibRGB(mod(f-1, size(fibRGB,1))+1, :), ...
          'LineWidth', 1.5, 'HandleVisibility', 'off')
    yLo6 = min(yLo6, w(1));  yHi6 = max(yHi6, w(2));
end
hold off
ax6 = gca;  ax6.YAxis(1).Color = 'k';  ax6.YAxis(2).Color = 'k';
% Symmetric limits on BOTH axes so their zero lines coincide (the solid/dashed
% pairs are read against one shared baseline).
lapM6 = max(cellfun(@(v) max(abs(v)), lapAx));
phiM6 = max(cellfun(@(v) max(abs(v)), upoAx));
if lapM6 > 0, ax6.YAxis(1).Limits = 1.1*[-lapM6 lapM6]; end
if phiM6 > 0, ax6.YAxis(2).Limits = 1.1*[-phiM6 phiM6]; end
grid on
xlim([yLo6 - ax6Half, yHi6 + ax6Half])
xlabel('y')
yyaxis left
legend('Location', 'northwest', 'FontSize', 25)   % upper left holds only flat tails


% The node AHEAD of the active one in the fiber's own direction of travel
% (activeNode(f) + propDir(f): the node above for a +y wave, the node below for
% a reversed, -y fiber; the third node for the defaults) is the nearest PASSIVE
% node the advancing action potential reaches next, so it carries the field the
% wave actually sees at the next node down the line -- ~3 orders of magnitude
% below the active-node dipole, which is why it is reported on its own rather
% than read off the full-span profile.  A fiber whose active node is the cap it
% travels towards has no node ahead and is skipped.

% Report each profile's extrema alongside the node integrals printed above, then
% the readings on the node ahead of the active one.
for f = 1:nFibers
    fprintf(['fiber %d axial:  LapUfull min = %12.5g  max = %12.5g   |   ' ...
             'Upois min = %12.5g  max = %12.5g\n'], ...
            f, min(lapAx{f}), max(lapAx{f}), min(upoAx{f}), max(upoAx{f}));
end
for f = 1:nFibers
    nAbove = activeNode(f) + propDir(f);        % next node in this fiber's direction of travel
    if nAbove < 1 || nAbove > nNodes, continue; end   % active node is the cap the wave runs into
    sAbove   = nodeSegIdx(nAbove);
    node3Bot = segYrel(sAbove,1) + y0All(f);    % the node ahead, this fiber
    node3Top = segYrel(sAbove,2) + y0All(f);
    y3c  = 0.5*(node3Bot + node3Top);
    yq3  = linspace(node3Bot, node3Top, 401).';
    lap3 = Fintp(xcAll(f)*ones(size(yq3)), yq3);
    fprintf(['fiber %d node %d (y = %.4f):  Upois = %12.5g   LapUfull = %12.5g' ...
             '   (over node: [%.5g, %.5g])\n'], ...
            f, nAbove, y3c, Uintp(xcAll(f), y3c), Fintp(xcAll(f), y3c), ...
            min(lap3), max(lap3));
end


% --- Enlarge x/y axis labels and tick labels on the 3D + standalone figures ---
% Raise in DESCENDING order so the run ends with 3 frontmost, 4 behind it, then
% 5 and 6 -- the figures read 3, 4, 5, 6 from the top of the stack.
for fignum = [6 5 4 3]
    figure(fignum);
    % Every axes in the figure, not just gca, so a multi-axes figure does not
    % leave its extra axes at the default font size.
    for axh = findobj(gcf, 'Type', 'axes').'
        axh.FontSize        = 25;    % tick labels
        axh.XLabel.FontSize = 25;    % x-axis label
        axh.ZLabel.FontSize = 25;    % z-axis label (3D surface, figure 4)
        % Walk the y RULERS rather than axh.YLabel: on a yyaxis axes the latter
        % points at the active side only, leaving the other label small.
        for k = 1:numel(axh.YAxis)
            axh.YAxis(k).Label.FontSize = 25;
        end
    end
end


% --- Normalize the RETURNED node integrals by the SINGLE-FIBER reference ------
% The division is deferred to here so every figure and report above reads the
% RAW integrals (figure 5's labels carry the ratio on their own second line).
% negRefAll/posRefAll are the per-fiber single-fiber references computed right
% after the node-integral loop.  Dividing by the reference MAGNITUDE keeps each
% lobe's sign: EAF^-_r ~ -1, EAF^+_r ~ +1; the deviation of |ratio| from 1 is
% the multi-fiber interaction.
intNegNode = intNegNode ./ abs(negRefAll);   % EAF^-_r: keeps its negative sign
intPosNode = intPosNode ./ abs(posRefAll);   % EAF^+_r: positive (ref > 0)

fprintf('single-fiber reference (per distinct radfib and active node):\n');
for k = 1:numel(rU)
    fprintf('  radfib = %g, node %d:  intNeg_single = %12.5g   intPos_single = %12.5g\n', ...
            rU(k), aU(k), negRefU(k), posRefU(k));
end
for f = 1:nFibers
    fprintf(['fiber %d normalized:  EAF^-_r = %10.6g   EAF^+_r = %10.6g   |   ' ...
             'dev%%: EAF^-_r = %8.2f   EAF^+_r = %8.2f   EAF_r = %8.2f\n'], ...
            f, intNegNode(f), intPosNode(f), ...
            100*(1 + intNegNode(f)), 100*(intPosNode(f) - 1), EAFr(f));
end

% -------------------------------------------------------------------------
function J = lagmat(zn, xE)
%LAGMAT  Barycentric Lagrange interpolation matrix: J(p,i) = l_i(xE(p)) for the
%   nodal (cardinal) basis on the points zn.  Differences are scaled by the
%   interval capacity so the barycentric weights stay O(1) even for ~1000 nodes
%   on a physically small interval (naive products under/overflow).
    zn = zn(:)';  xE = xE(:);
    n  = numel(zn);
    C  = 4 / (max(zn) - min(zn));              % capacity scaling
    w  = ones(1, n);
    for i = 1:n
        w(i) = 1 / prod(C * (zn(i) - zn([1:i-1, i+1:n])));
    end
    D = xE - zn;                               % numel(xE) x n
    hit = (D == 0);
    D(hit) = 1;                                % avoid 0-division; fixed below
    T = w ./ D;
    J = T ./ sum(T, 2);
    for p = find(any(hit, 2))'
        J(p, :) = 0;  J(p, hit(p, :)) = 1;     % evaluation exactly on a node
    end

% -------------------------------------------------------------------------
function signed_contour(X, Y, F, lev)
%SIGNED_CONTOUR  Overlaid contour lines whose colour encodes the sign of the
%   field: positive levels are drawn in red (solid), negative levels in blue
%   (dashed), so positive and negative regions are distinguished at a glance.
    pos = lev(lev > 0);  neg = lev(lev < 0);
    % contour(...,V) reads a 2+ element V as a level LIST but a scalar V as a
    % level COUNT, so pad a lone level to a 2-vector of the same value.
    if isscalar(pos), pos = [pos pos]; end
    if isscalar(neg), neg = [neg neg]; end
    if ~isempty(neg)
        contour(X, Y, F, neg, 'LineColor', [0 0 1], 'LineStyle', '--');
    end
    if ~isempty(pos)
        contour(X, Y, F, pos, 'LineColor', [1 0 0], 'LineStyle', '-');
    end

