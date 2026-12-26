function duFull = CreateDipoleSource(xc, y1, xg, yg, theta, fr, hardMask, peakRatio)

m_Cn = 3.14e-9; 
m_Cm = 1.87e-11; 
m_Rf = 1.26e8; 

CnRf = m_Cn * m_Rf;

%CreateDipoleSource  Masked, charge-neutral 2D dipole current source duFull.
%
%   duFull = CreateDipoleSource(xc, y1, xg, yg)
%   duFull = CreateDipoleSource(xc, y1, xg, yg, theta)
%   duFull = CreateDipoleSource(xc, y1, xg, yg, theta, fr)
%
%   Rebuilds the dipole forcing used in NeuralDipole2D.m from the dipole position
%   -- xc (fiber-centre x) and y1 (dipole reference position, see below) -- on the
%   grid defined by the 1D coordinate vectors xg, yg.  An optional angle theta
%   rotates the whole dipole (field and its node mask) about its centre.  Every
%   other quantity is either fixed to its NeuralDipole.m value or deduced from
%   xc/y1.
%
%   The source is the TWO-DIMENSIONAL version of the 1D Laplacian approximation
%   (duvec_approx in NeuralDipole.m), now a SINGLE derivative-of-Gaussian lobe
%
%       L^1D(y) = dGauss1D(A, yc, c),
%
%   where dGauss1D is the derivative of a Gaussian,
%
%       dGauss1D(A,b,c) = -2*A*( (y-b)/c^2 ) * exp( -((y-b)/c)^2 ),
%
%   i.e. one antisymmetric +/- lobe pair centred on yc (negative below yc,
%   positive above, since A < 0).  The broad A1 = 1720 lobe of the old two-lobe
%   fit is dropped, exactly as in NeuralDipole.m.  The amplitude A and width c are
%   set by the fiber radius fr from least-squares fits of the data Laplacian
%   d^2 u_m/dy^2 to a single dGauss lobe (see CheckDipoleApprox.m):
%
%       fr = 0.1 (default): the TWO-SIDED single-node fit of NeuralDipoleTest.m
%                 (EAF-matched per-side lobes of the FH node, scaled to a node
%                 surrounded by myelin):
%                   negative lobe (ahead of the front): |A| = 10005, c = 0.00314
%                   positive lobe (behind the front):   |A| = 11762, c = 0.00326
%       fr = 0.5 :  A = -14490,  c = 0.00405   (legacy symmetric fit)
%
%   The 1D dGauss becomes a 2D field -- the derivative-of-Gaussian taken along the
%   fiber (y) axis and confined transversely to the fiber width by a Gaussian in
%   x -- which is then masked to the active node square (which follows the dipole
%   and is centred on the lobe centre = the field's +/- zero-crossing) and
%   charge-neutralized so that int(duFull) = 0 -- i.e. a dipole, whose Poisson
%   solution is a dipole and not a monopole.
%
%   Inputs
%     xc      - x-coordinate of the fiber centre (dipole transverse centre)
%     y1      - dipole reference position: the broad-lobe position of the OLD
%               two-lobe fit, kept so existing drivers work unchanged.  The
%               dipole (lobe/node) centre is yc = y1 + dlobe = y1 + 0.049.
%     xg, yg  - 1D mesh coordinate vectors defining the grid
%     theta   - (optional) rotation angle in RADIANS, counter-clockwise about the
%               dipole centre.  theta = 0 (default) leaves the dipole along the
%               fiber (y) axis; theta = pi/2 makes its axis parallel to x.
%     fr      - (optional) fiber radius selecting the fitted lobe (A,c): 0.1
%               (default) or 0.5.  Any other value falls back to the fr = 0.1 fit.
%     hardMask  - (optional, default true) clip the field to the node square;
%               pass false for the smooth, paper-faithful source (see below).
%     peakRatio - (optional) OVERRIDE of the two-sided fit by a SYMMETRIC lobe:
%               when given, both sides use the averaged (|A|, c) of the fit and
%               the positive lobe's width is divided by peakRatio (equal areas,
%               peak ratio = peakRatio).  Pass 1 for the symmetric dipole (what
%               CurrentDipoleKernel2D uses for its exact single-fiber null).
%               Omit / [] for the fitted two-sided lobes.
%
%   Outputs
%     duFull  - source field, size numel(yg) x numel(xg)

    if nargin < 5 || isempty(theta), theta = 0;   end
    if nargin < 6 || isempty(fr),    fr    = 0.1; end
    % hardMask (default true, the legacy behaviour): clip the field to the node
    % square.  NOTE the clip lands at substantial amplitude (~65% of peak at the
    % y-edges, ~37% at the x-edges), so it makes the source DISCONTINUOUS -- the
    % paper's Eq. (Gauss2D) itself carries no mask, and the unmasked field decays
    % to ~1e-4 of peak within two node widths anyway.  Pass false for the smooth,
    % paper-faithful source (used by the spectral projection path, where the
    % discontinuity would otherwise ring and pollute the recovered Laplacian).
    if nargin < 7 || isempty(hardMask), hardMask = true; end
    % peakRatio: [] (default) = the fitted two-sided lobes below; a number =
    % symmetric override (averaged lobe, positive side narrowed by peakRatio).
    if nargin < 8, peakRatio = []; end

    % ---- Fixed parameters (same as NeuralDipole2D.m) ----
    nodeSize = 0.01;                    % node side (square)
    fiberW   = nodeSize;               % fiber width (x-extent) = node side

    % Lobe parameters, PER SIDE of the zero crossing (phi_e orientation: with
    % A < 0 the dGauss is NEGATIVE above the centre, i.e. ahead of a forward
    % front, and positive below).  Default: the single-node fit of
    % NeuralDipoleTest.m -- the EAF-matched per-side lobes of the FH node
    % (area |A| = the lobe's EAF, width from its peak), scaled to a node
    % surrounded by myelin (area x 1.128, width x 0.414).  The negative lobe
    % takes the fit's phi_m-POSITIVE lobe and vice versa (Eq. 8 flips the sign).
    % fr = 0.5 keeps the legacy symmetric CheckDipoleApprox fit.
    if abs(fr - 0.5) < 1e-9
        Aabv = -14490;  cabv = 0.00405;    % legacy symmetric, fr = 0.5
        Ablw = -14490;  cblw = 0.00405;
    else
        Aabv = -10005;  cabv = 0.00314;    % negative lobe above (fit: upper side)
        Ablw = -11762;  cblw = 0.00326;    % positive lobe below (fit: lower side)
    end
    if ~isempty(peakRatio)                 % symmetric override
        Aabv = (Aabv + Ablw)/2;  Ablw = Aabv;
        cabv = (cabv + cblw)/2;  cblw = cabv / peakRatio;
    end
    c2 = max(cabv, cblw);                  % widest lobe (for the comments/tails)
    dlobe = 0.349 - 0.300;             % y1 -> lobe-centre offset (old lobe gap,
                                       % kept so callers place the dipole as before)

    % ---- Deduced from the inputs ----
    y2 = y1 + dlobe;                   % lobe centre = dipole centre
    cx = fiberW/2;                     % transverse width -> field confined to fiber

    % dGauss2D: 2D version of the dGauss1D kernel of L^1D -- the same
    % y-derivative of a Gaussian, additionally confined transversely by a
    % Gaussian envelope in x.
    dGauss2D = @(A,bx,by,cbx,cby,XX,YY) ...
                    2.*A.*((YY-by)./cby.^2) ...
                    .* exp(-((XX-bx)./cbx).^2 - ((YY-by)./cby).^2);

    % Active-node centre in y: a single dGauss lobe is exactly antisymmetric
    % about its centre, so the +/- zero-crossing IS the lobe centre -- the node
    % square centred there holds a balanced +/- dipole (no fzero needed).
    ynode = y2;

    % ---- Mesh from the supplied 1D coordinate vectors ----
    [XG, YG] = meshgrid(xg, yg);

    % ---- Rotate the dipole by theta (CCW) about its centre (xc, ynode) ----
    % Evaluate the axis-aligned dipole in a frame rotated by -theta, so the
    % dGauss lobe pair and the node mask turn together as one rigid pattern (the
    % derivative stays aligned with the local fiber axis YL).
    ct = cos(theta);  st = sin(theta);
    XL = xc    + ct*(XG - xc) + st*(YG - ynode);   % dipole-frame x (transverse)
    YL = ynode - st*(XG - xc) + ct*(YG - ynode);   % dipole-frame y (along axis)

    % ---- Dipole field, confined to the active node square ----
    % (Only the node holding the dipole matters; the other nodes lie >> a lobe
    %  width away, so a single-node mask is exact to rounding.  With c2 ~ 0.004 the
    %  +/- peaks sit at ynode +/- c2/sqrt(2) ~ +/- 0.003, inside the node, so the
    %  mask keeps the full peak pair and clips only the decaying tails at the node
    %  edge.)
    %
    % ASYMMETRIC PEAKS AT EQUAL AREAS (Table A2): the axial width is made
    % side-dependent -- the POSITIVE lobe (the CSD_max side; YL < y2 for A2 < 0,
    % i.e. BEHIND a forward-propagating front) is narrowed by peakRatio.  A
    % dGauss half-lobe has peak ~ |A|/c but AREA = |A| independent of c, so this
    % raises the positive peak by exactly peakRatio while both half-lobe areas
    % stay |A| -- the source remains analytically charge-neutral (a dipole, not a
    % monopole) and the Neumann-Poisson solvability is untouched.  The price is a
    % slope kink at the zero crossing (the field itself stays continuous at 0),
    % far milder than the hard-mask edge.  The side test uses the DIPOLE-frame
    % YL, so the asymmetry rotates rigidly with theta (a reversed fiber carries
    % the mirror image, its sharp positive lobe above the node centre).
    % Side-dependent amplitude AND width (the two-sided fit); in the symmetric
    % override only the width differs by peakRatio.
    AyLoc = Aabv * ones(size(YL));  cyLoc = cabv * ones(size(YL));
    AyLoc(YL < y2) = Ablw;          cyLoc(YL < y2) = cblw;
    duFull = dGauss2D(AyLoc, xc, y2, cx, cyLoc, XL, YL);

    if hardMask
        % Edge rows/columns are kept on BOTH sides with a tolerance: without it,
        % floating-point rounding of ynode -/+ nodeSize/2 against the grid dropped
        % the bottom row of the source for some node positions (e.g. centres
        % 0.895, 1.315 on a 0.0005 grid but not 0.265), the neutralisation below
        % then rescaled the other lobe by ~4.8 %, and the dipole lost its
        % antisymmetry -- a reversed (theta = pi) fiber read ~6 % differently
        % from a forward one on the same node.
        tolM = 1e-9;
        nodeMask = (XL >= xc - fiberW/2 - tolM)    & (XL <= xc + fiberW/2 + tolM) ...
                 & (YL >= ynode - nodeSize/2 - tolM) & (YL <= ynode + nodeSize/2 + tolM);
        duFull(~nodeMask) = 0;
    end

    % ---- Charge-neutralize (zero net integral -> dipole, not monopole) ----
    % NOTE for the two-sided fit: its lobe areas differ (11762 vs 10005, the
    % fitted net EAF surplus); this step rescales the positive lobe to the
    % negative lobe's area, so the retained asymmetry is the SHAPE (widths and
    % hence peak ratio), not the net -- required by the pure-Neumann solve.
    % The lobe pair is antisymmetric, but the grid points are not exactly
    % symmetric about ynode (and a rotated mask can clip asymmetrically), so
    % balance the discrete +/- sums.
    Ipos = sum(duFull(duFull > 0));
    Ineg = -sum(duFull(duFull < 0));
    if Ipos > 0
        duFull(duFull > 0) = duFull(duFull > 0) * (Ineg / Ipos);
    end

    duFull = duFull ./CnRf;
end
