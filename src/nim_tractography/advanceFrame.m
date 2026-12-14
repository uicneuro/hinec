function [tracts, frames, info] = advanceFrame(w, mf, dom, seeds, dir0, h, smax, varargin)
%ADVANCEFRAME  Moving frames tractography: transport of the full moving frame
%              with the connection 1-forms (de = [w] e along the fibre).
%
%   [tracts, frames, info] = advanceFrame(w, mf, dom, seeds, dir0, h, smax)
%
%   The fibre through a seed is followed as a curve x(s) (s = arc length)
%   that carries its moving frame E(s) = (e_1; e_2[; e_3]) (one frame
%   vector per row):
%
%       dx/ds = e_1,     dE/ds = Omega E,     Omega_ij = w_ij(e_1) = sum_k wij_k e_1k.
%
%   The frame is advanced by the connection 1-forms w_ij = < d e_i, e_j >
%   evaluated on the direction of travel (the change of the frame is
%   de_i = sum_j w_ij e_j), and the position by the first frame vector.
%   Omega is skew-symmetric with the three entries
%       kappa_1 = w_12(e_1),  kappa_2 = w_13(e_1)     curvature components,
%       tau     = w_23(e_1)                           twist of the normal plane,
%   |kappa| = sqrt(kappa_1^2 + kappa_2^2) is the curvature of the fibre.
%
%   Step: with Omega frozen over a step the pose (x, E) has the closed-form
%   solution (exponential of the pose, a rotation plus an arc/helix)
%       E_{n+1} = exp(h Omega) E_n,
%       x_{n+1} = x_n + sum_j [ int_0^h exp(s Omega) ds ]_1j e_j,
%   evaluated with the Rodrigues formulas. The frame therefore stays
%   exactly orthonormal and right-handed without re-orthogonalization, and
%   the step is EXACT wherever Omega is constant along the fibre (circular
%   arcs in 2-D, helices in 3-D), for any step size. 'Order' selects
%       1  Omega frozen at the start of the step (Lie-Euler),
%       2  exponential midpoint rule (Omega at the half step), 2nd order,
%       4  commutator-free 4th-order Lie group method CF4 (Celledoni,
%          Marthinsen & Owren 2003): four connection evaluations and two
%          exponentials per step, like RK4 in cost.
%   All of them keep the exactness for constant Omega.
%
%   Gauge: the connection components wij_k are those of the frame field of
%   the data, Et(x). The transported frame E differs from Et(x) by a
%   rotation G = E Et' (sign flips of the axial data, drift, a different
%   normal-plane orientation), and the frame field G Et has the connection
%   G w G' + dG G'. The step uses Omega = G Omegat G' with Omegat the
%   contraction of the data's wij_k with the direction of travel, so the
%   components are always applied in the transported frame's own
%   coordinates (for axial data this is the "flip if the dot product is
%   negative" of streamline tractography, extended to the whole frame).
%
%   Inputs
%       w      connection components wij_k = e_j . d(e_i)/dx_k of the data
%              frames: the nodal array [N+1 x N+1 x Nx x Ny x m x m x expdim]
%              (2-D domain) or [N+1 x N+1 x N+1 x Nx x Ny x Nz x m x m x
%              expdim] (3-D domain) of Computeconnection (evaluated along
%              the tract with interpGLL), or a function handle wq = w(X)
%              returning [nq x m x m x expdim] for query points X [nq x expdim]
%       mf     the data frames: the nodal array [N+1 x N+1 x Nx x Ny x m x
%              spacedim] or [N+1 x N+1 x N+1 x Nx x Ny x Nz x m x spacedim]
%              of diffvectomf (interpolated with interpGLL and
%              re-orthonormalized), or a function handle Eq = mf(X)
%              returning [nq x m x spacedim]. They give the frame at the
%              seeds and the gauge G along the tract. May be [] when
%              'Frame0' is given (then G = I is assumed).
%       dom    structure of TractDomain2D or TractDomain3D (needed for nodal
%              w, mf), or for function handles any structure with the
%              domain extent xlim, ylim [, zlim]; a tract stops when it
%              leaves this extent
%       seeds  [nseed x expdim] seed points
%       dir0   [1 x spacedim] or [nseed x spacedim] initial direction: the
%              sign of e_1 at the seed is chosen to continue it (e_2 is
%              flipped with e_1, so the frame stays right-handed)
%       h      step in arc length (the frame scheme has no stability limit;
%              h is set by accuracy and by the resolution of the data: keep
%              h*theta below 'MaxTurn', see below)
%       smax   maximum arc length followed from the seed; a tract stops
%              earlier when it leaves the domain (the last segment is cut
%              at the boundary), when the next step would turn the frame by
%              more than 'MaxTurn' (or when the data's e_1 at its end is
%              more than 'MaxTurn' from the heading at its start), or when
%              the connection is not finite
%
%   Options (name/value pairs)
%       'Order'   1, 2 or 4 (default 4), see above
%       'Mode'    'transport' (default): the frame is carried along by the
%                 connection only; the data enter through wij_k and the
%                 gauge, and the direction of travel is the transported e_1.
%                 'reanchor': after every step the frame is replaced by the
%                 data frame at the new point with the signs of its vectors
%                 chosen by the transported frame, i.e. the transport fixes
%                 the orientation and provides the curvature of the step,
%                 the data fix the direction (closest to streamline
%                 tractography; limits drift when the connection is noisy).
%                 'adaptive': transport, but the frame is re-anchored (as
%                 in 'reanchor') after a step at whose end the transported
%                 e_1 has drifted from the data's e_1 by 'ReanchorTol' or
%                 more; elsewhere the transported frame is kept. The
%                 transported heading is trusted while it agrees with the
%                 data and snapped back to them when it does not.
%       'ReanchorTol'
%                 drift angle in radians (default 1e-3) at or above which
%                 the 'adaptive' mode re-anchors: the angle between the
%                 transported e_1 and the data's e_1 (modulo sign) at the
%                 end of the step. 0 re-anchors after every step like
%                 'reanchor', Inf never, like 'transport'. Ignored by the
%                 other modes ('ExitTol' of the hold scheme had it as its
%                 default before 2026-11-17). The default is an order of magnitude below
%                 the heading error of a one-voxel CF4 step across a bend
%                 (~1e-2 rad) and above the step-to-step wobble of the
%                 interpolated test data at normal steps, so it fires on
%                 every one-voxel step across a sharp bend (80% of them on
%                 the interpolated data), on about 30% of the steps at
%                 h = 0.16 there, where it still lowers the tract error,
%                 and on at most a fifth of the steps elsewhere, without
%                 effect on the error there.
%       'Twist'   'data' (default): tau = w_23(e_1) from the data;
%                 'zero': tau is dropped, the normal plane (e_2, e_3) is
%                 transported without rotation about e_1 (rotation-
%                 minimizing / Bishop transport), which is the right choice
%                 where the data's normal-plane frame is arbitrary
%                 (lambda_2 ~ lambda_3). The fibre followed is the same in
%                 the limit h -> 0 (the curvature vector kappa_1 e_2 +
%                 kappa_2 e_3 is the same vector in space), but with tau
%                 dropped Omega is no longer constant along a helix in the
%                 transported frame, so the step is exact there only to the
%                 order of the integrator (exact helix of TractDomain3D,
%                 h = 0.1: 1e-2 for 'Order' 1, 8e-7 for 'Order' 4, against
%                 1e-16 with 'data'). Note
%                 that a re-anchoring ('reanchor', and 'adaptive' where it
%                 fires) replaces the whole frame, so the rotation-
%                 minimizing normal plane is reset to the data's normal
%                 plane at every re-anchored point and kept only between
%                 re-anchorings.
%       'Frame0'  explicit seed frames, [m x spacedim] (all seeds) or
%                 [nseed x m x spacedim], used instead of the data frame
%                 at the seed (dir0 is then ignored)
%       'Confidence'
%                 the MMF-4h hold scheme (default [], off): a handle
%                 c = cl(X) returning the confidence of the data at the rows
%                 of X [nq x expdim] (for DTI the linear shape measure
%                 CL = (lambda_1 - lambda_2)/lambda_1, or the anisotropy of
%                 a crossing's averaged tensor), or a nodal field of the
%                 layout [N+1 N+1 Nx Ny] / [N+1 N+1 N+1 Nx Ny Nz] of the
%                 domain. Where c < 'HoldMin' the data are degenerate (a
%                 crossing fitted as a pancake): at such a stage point the
%                 connection is NOT read from the data but HELD, Omega_hold
%                 = the running mean of the connection at the last 'HoldK'
%                 TRUSTED nodes (outside the zone, with data, and with
%                 rotation rate theta <= 'HoldCap'), taken in the carried frame - the only frame in
%                 which "the same curvature as before" is defined - with
%                 its twist Omega_23 set to zero ('HoldTwist' 'zero',
%                 default) or kept ('hold'), or with its curvature set to
%                 zero as well ('HoldCurvature' 'zero': a straight coast;
%                 default 'hold'). Omega being constant along the coast the
%                 exponential step is exact there: the pose follows the
%                 osculating circle of its last trusted pose (or the
%                 osculating helix with the twist held), through the
%                 degenerate zone, and nothing in the integrator changes.
%                 Without a trusted node yet the coast is straight. In the
%                 re-anchoring modes the frame is never re-anchored at a
%                 node with c < 'HoldMin', and the heading test of
%                 'MaxTurn' against the data's e_1 is not applied there (the
%                 data's axis means nothing in the zone). On leaving the
%                 zone (a node with c >= 'HoldMin' after one below) the
%                 frame is always re-anchored, whatever its drift (a data
%                 direction more than 'MaxTurn' from the heading at the
%                 start of the step is still a 'turn', and in 'transport'
%                 mode there is no re-anchoring), unless 'AgreeTol' is
%                 given (2026-12-02): then only where the data's e_1 is
%                 within that angle of the carried one, and elsewhere the
%                 coast goes on through the trusted data. The exit test of
%                 'ExitTol', which stopped a tract leaving with a drift
%                 above it ('exit'), is obsolete since 2026-11-23 and
%                 commented out below. So is 'ExitDelay' (2026-11-02 to
%                 2026-11-23), which carried the coast on for n more steps
%                 beyond the zone's edge before the re-anchoring: the coast
%                 now ends at the first trusted node. A coast of more than
%                 'CoastMax' consecutive steps started in the zone stops the
%                 tract ('coast'; default Inf). A non-finite confidence is
%                 no data, which counts as the zone (2026-11-24): the
%                 tract coasts (or marches) through it on its buffer, such
%                 nodes never enter the buffer, and the frame is re-anchored
%                 where the data return. (Before, the connection was read
%                 there; its NaN, taken as zero since 'nan' no longer stops
%                 a tract, made the tract run straight and filled the buffer
%                 with zero curvature.)
%                 The ring is kept in the carried frame, so a re-anchoring
%                 with three frame vectors, which changes its normal plane,
%                 turns the ring with it. The nodes in the zone are reported in
%                 info.coasted, the confidence in info.confidence and the
%                 Omega used at every node in info.held.
%                 MMF-4s ('HoldCurvature' 'march'): instead of being held
%                 constant, the curvature kappa =
%                 Omega_12 and the transverse component sigma = w_12(e_2) =
%                 div e_1 of the data's connection (the fan-out of the
%                 fibres, which transports the axon density lambda by
%                 d ln lambda/ds = -sigma) are MARCHED through the zone,
%                   d sigma/ds = -sigma^2 + div(kappa e_2),  d kappa/ds = -kappa sigma,
%                 the first the flatness law of the planar connection, the
%                 second the closure div(kappa e_1) = 0, which scales the
%                 curvature with the fan-out, from their means over the
%                 ring of trusted nodes, anchored
%                 at the mean arc length of those nodes. The divergence
%                 term D = div(kappa e_2) = d kappa/d e_2 - kappa^2, which
%                 the zone cannot give, is zero ('HoldDivergence' 'zero',
%                 default) or held at its mean over the ring ('hold': at
%                 every trusted node D is measured by central differences
%                 of the data's curvature along e_2 over the step h, and
%                 left out where a probe falls into the zone). With
%                 D = 0 the ratio kappa/sigma is constant along the coast,
%                 kappa(s) = kappa_0/u and sigma(s) = sigma_0/u with u = 1
%                 + sigma_0 (s - s_0): the coast is a logarithmic spiral (a
%                 circle for sigma_0 = 0, a straight ray for kappa_0 = 0),
%                 exact for the fields of concentric circles, of
%                 logarithmic spirals and of rays through a point; with D
%                 held, u'' = D u (u a cosh or a cos). The connection so
%                 prescribed along the coast is evaluated at the stage
%                 points of the step, so the CF4 integrates it to fourth
%                 order. A coast whose u falls below 0.1 (converging fibres
%                 approaching the focus of their fan, where the marched
%                 curvature would exceed ten times the trusted one) stops
%                 the tract ('focus'). The transverse component used at
%                 every node - the data's at a trusted node, the held mean
%                 or the marched value in the zone - is returned in
%                 info.spread (for every hold mode).
%                 With three frame vectors (m = 3; 2026-11-02) the law is
%                 the matrix one. In the carried frame, rotation-minimizing
%                 along the coast, the curvature vector a = (Omega_12,
%                 Omega_13) and the transverse block B_pq = e_p . d e_1/d e_q
%                 (p, q = 2, 3) of the data's connection obey
%                   dB/ds = -B^2 + D,   da/ds = -B' a,
%                 the first the flatness of the connection (the Riccati
%                 equation of the congruence; its trace is Raychaudhuri's),
%                 the second the closure d(a^flat) = 0 that div(kappa e_1) =
%                 0 is for a planar field. D is taken zero, so that with
%                 U = I + (s - s_0) B_0, B = B_0 U^-1 and a = U^-T a_0: the
%                 fan-out across the curvature (a fibre bundle turned about
%                 an axis) leaves the curvature alone, and a helix's B_0
%                 turns a by its torsion to first order. u = det U, the
%                 inverse of the density the coast carries, is 1 + sigma_0
%                 (s - s_0) on a planar field and its u < 0.1 stops the
%                 tract ('focus'); info.spread is the trace of B. The law
%                 holds in a rotation-minimizing frame, so m = 3 needs 'Twist'
%                 'zero'; 'HoldTwist' and 'HoldDivergence' 'hold' are not
%                 defined for it.
%       'SeedFollow'
%                 the hold scheme (2026-12-08): true = a tract whose seed is
%                 in the untrusted region (finite confidence below 'HoldMin')
%                 reads the data like the scheme without the hold (MMF-4a)
%                 from the seed until its first node whose own confidence is
%                 at least 'HoldMin'; from that node on the hold scheme
%                 applies as usual. The nodes before it are not trusted: they
%                 do not enter the buffer, which starts at that node. No data
%                 (NaN) stays untrusted. A seed in trusted data is not
%                 affected. Default false. Not with 'SeedGrace' > 0.
%       'SeedHeading'
%                 with 'SeedFollow' and 'Guide' (2026-12-08, scheme 1 of
%                 MMF-4c): [nseed x spacedim], a direction for each seed (NaN
%                 rows: none). A seed in the zone with a direction starts with
%                 its e_1 turned onto it (the caller gives the largest CSD
%                 peak) and follows the guide like a tract inside the zone;
%                 where the guide has no direction within 'GuideTol' it reads
%                 the data as with 'SeedFollow' alone, and takes the guide
%                 again at the next node of the zone that has one. All this
%                 until its first trusted node.
%       'GuideFollowOnly'
%                 with 'Guide' and 'SeedFollow' (2026-12-09, MMF-4s from every seed): true =
%                 only a tract still following from its seed in the zone
%                 ('SeedFollow', before its first trusted node) takes the
%                 guide; a tract that has reached trusted data and enters the
%                 zone again coasts on its buffer as without 'Guide'. Default
%                 false (every node of the zone takes the guide: MMF-4c).
%       'SeedFillBuffer'
%                 with 'SeedFollow' (2026-12-10, MMF-4s from every seed, with the buffer
%                 filled): true = the steps of a tract following from its seed
%                 in the zone (on the guide, or reading the data) enter the
%                 buffer; once the buffer holds 'HoldK' connections the follow
%                 ends and the tract coasts on the buffer, as a tract of the
%                 zone, until trusted data. A step in the zone gives no sigma.
%                 Default false.
%       'SeedBorrow'
%                 the hold scheme (2026-12-08, scheme 3, a trial): a struct with
%                 H and K [nseed x spacedim] (NaN rows: none), the heading and
%                 the curvature vector de_1/ds of a tract from trusted data near
%                 the seed. A seed with them starts with e_1 turned onto H and
%                 a buffer of one connection, Omega_1j = e_j . K, and is
%                 tracked by the scheme as a node of the zone (with 'Guide' it
%                 follows the guide). It overrides 'SeedFollow' and
%                 'SeedHeading' for that seed.
%       'SeedGrace'
%                 the hold scheme: arc length from the seed, in domain units,
%                 over which the data are read whatever their confidence
%                 (default 0: none; 2026-11-25). A tract seeded in the
%                 untrusted region has no trusted node, and the hold would
%                 coast it straight from the seed; with a grace g every
%                 stage point and node at arc length s <= g from the seed
%                 with finite confidence counts as trusted: the connection
%                 is read from the data, the frame is re-anchored as in the
%                 trusted data, and the nodes enter the buffer. Beyond g
%                 the scheme applies as usual by the confidence (MMF-4h
%                 holds, MMF-4s marches, on the buffer the grace filled).
%                 A grace node whose measured confidence is below HoldMin
%                 (or that has no data) gives the buffer its connection
%                 (curvature) but not its transverse component sigma (the
%                 fan-out): the data there are the blended crossing, and
%                 their sigma made MMF-4s stop at a false focus
%                 (2026-11-25). Sigma is the mean over the buffer's other
%                 nodes, 0 when every node is such a grace node (the coast
%                 is then a circle).
%                 No data (NaN) stays untrusted in the grace. info.coasted
%                 is false at the grace nodes; info.confidence keeps the
%                 measured value.
%       'HoldMin' confidence below which the data are degenerate (default 0.2)
%       'HoldK'   length of the running mean of trusted connections (default 3)
%       'HoldCap' largest rotation rate theta of a trusted connection that
%                 enters the mean (default Inf)
%       'CoastMax'
%                 largest number of consecutive steps started in the zone
%                 (default Inf)
%       'AgreeTol'
%                 the hold scheme: largest angle, in radians, between the
%                 carried e_1 and the data's e_1 (modulo sign) with which a
%                 tract coming out of the zone is re-anchored (default Inf:
%                 always, no test; 2026-12-02). Where a coasting tract
%                 reaches a trusted node whose data disagree with its
%                 heading by more than this, THE COAST GOES ON: the frame is
%                 not re-anchored there, the node is reported as coasted
%                 and does not enter the buffer, and the next step keeps the
%                 held (or marched) connection at every stage whatever the
%                 confidence, until a trusted node where the data agree,
%                 where the frame is re-anchored as before. So a trusted
%                 place inside a crossing whose axis follows the other
%                 bundle, or an arm of the other bundle, no longer turns
%                 the tract into it. The angle is the one 'ExitTol' tested,
%                 but 'ExitTol' stopped the tract ('exit'); here nothing
%                 stops it: it ends where a coast ends ('CoastMax', which
%                 these steps count towards, 'focus', the domain). Only in
%                 the re-anchoring modes ('reanchor', 'adaptive'); in
%                 'transport' mode nothing is re-anchored and the option
%                 has no effect.
%       'Guide'   the hold scheme: a direction of the data to follow inside
%                 the zone (2026-12-03; default [], none). A handle
%                 g = guide(X, e1) that returns, for the rows of X
%                 [nq x expdim] and the carried headings e1 [nq x spacedim],
%                 a direction that a tract with that heading may follow
%                 there [nq x spacedim] (modulo sign; a row of NaN where
%                 the data give none), e.g. the CSD peak nearest the heading
%                 where the tensor is a crossing fitted as a pancake. At
%                 every node of the zone (below 'HoldMin', without data,
%                 or held by 'AgreeTol') whose guide is finite and within
%                 'GuideTol' of the carried e_1, the frame is turned onto
%                 it by the smallest rotation: the node is GUIDED
%                 (info.guided). The step that starts at a guided node does
%                 not take the held or marched connection of the buffer at
%                 its stages in the zone but the connection of the guide
%                 itself: a constant curvature in the plane of the heading
%                 and of the guide at the end of the straight step
%                 (X + h e_1), of total turn the angle between the two.
%                 Where the guide has no direction within 'GuideTol' at
%                 X + h e_1 the step keeps the connection of the coast,
%                 held or marched. On a guide whose lines are
%                 circles of radius R the turn is atan(h/R) for h/R, so the
%                 step follows them to (h/R)^2/3 of the turn. A guided node
%                 stays a node of the zone: it is reported as coasted, it
%                 does not enter the buffer, the frame is not re-anchored
%                 on the data's e_1 there, and on leaving the zone the
%                 tract is re-anchored as after a coast. But it does not
%                 coast blind: a step that takes the connection of the
%                 guide does not count towards 'CoastMax' (the count
%                 restarts), and the 'focus' stop of MMF-4s is not applied
%                 at a guided node.
%                 Where the guide gives nothing the tract coasts as without
%                 it, on its buffer. Needs 'Confidence'.
%       'Pull'    the hold scheme (2026-12-14, Sehun "implement 1 to MMF-4s"):
%                 a direction of the data, g = pull(X, e1), that corrects the
%                 coast. At every node of the zone that coasts on its buffer
%                 (not one that follows 'Guide'), where pull gives a
%                 direction within 'PullTol' of the carried e_1 (modulo
%                 sign), e_1 is turned part of the way onto it: onto the
%                 unit vector along (1 - w) e_1 + w g, w = 'PullWeight', by
%                 the smallest rotation. The coast keeps the buffer's
%                 curvature; only the heading is corrected. Such a node is
%                 marked in info.pulled. Default [] (none).
%       'PullWeight'
%                 w in [0, 1] (default 0: no pull; 1 turns e_1 onto g).
%       'PullTol'
%                 largest angle, in radians, between e_1 and the pull
%                 direction at which it pulls (default 0.6).
%       'GuideTol'
%                 largest angle, in radians, between the carried e_1 and
%                 the guide (modulo sign) at which the guide is followed
%                 (default Inf: whatever the angle, at most pi/2)
%       'ExitTol' OBSOLETE since 2026-11-23: still accepted, so that old
%                 callers run, but ignored whatever its value, with the
%                 warning advanceFrame:obsoleteExitTol. A tract leaving
%                 the zone is always re-anchored (the behaviour of the
%                 former default Inf) and the stop 'exit' no longer
%                 occurs. (Was: largest drift, in radians, of a tract
%                 leaving the zone; default Inf, 'ReanchorTol' before
%                 2026-11-17.)
%       'ExitDelay'
%                 OBSOLETE since 2026-11-23: still accepted, so that old
%                 callers run, but ignored whatever its value, with the
%                 warning advanceFrame:obsoleteExitDelay. The coast ends at
%                 the first trusted node beyond the zone, where the tract is
%                 re-anchored (the behaviour of the former default 0).
%                 (Was: steps of coast beyond the zone's edge before the
%                 exit test, later the re-anchoring; default 0.)
%       'HoldTwist', 'HoldCurvature'
%                 'zero' | 'hold' for the twist (default 'zero') and
%                 'hold' | 'zero' | 'march' for the curvature (default
%                 'hold') of the held connection; 'march' is the MMF-4s
%                 scheme described under 'Confidence'
%       'HoldDivergence'
%                 'zero' (default) | 'hold': the divergence term of the
%                 march of MMF-4s, zero or held at its mean over the
%                 trusted nodes of the ring (needs the data frames mf;
%                 m = 2 only)
%       'MaxTurn' largest rotation of the frame allowed in one step, in
%                 radians (default 0.5): a tract stops, at its current
%                 point, before a step in which h*theta exceeds it at any
%                 stage, theta = sqrt(kappa_1^2 + kappa_2^2 + tau^2) being
%                 the rotation rate of the frame (|Omega| in the sense
%                 theta^2 = -tr(Omega^2)/2). The exponential step is exact
%                 for any h*theta, but beyond ~0.5 radian the step no longer
%                 resolves the turning of the fibre (the data are sampled
%                 once or four times over a large fraction of a turn, at
%                 2*pi the arc closes on itself), and a large theta usually
%                 means the data are singular there (crossing, isotropic
%                 voxel). This is the frame counterpart of the angle
%                 threshold of streamline tractography. Inf disables it.
%                 'MaxTurn' also applies to the heading as the data see
%                 it: a step at whose end the data's e_1 is more than
%                 MaxTurn (modulo sign, so at most pi/2) from the heading
%                 at its start is not taken either, with the same reason
%                 'turn'. In the re-anchoring modes that is the turn the
%                 re-anchoring would realise, the counterpart of the angle
%                 test between consecutive directions of streamline
%                 tracking, which a snap to the data could otherwise
%                 bypass; in 'transport' mode it stops a tract whose
%                 transported heading the data contradict beyond
%                 'MaxTurn' (not evaluated when mf is []). A tract also stops
%                 before a step whose connection is not finite at some
%                 stage.
%
%   Outputs
%       tracts  cell {nseed x 1} of [npts x spacedim] tract points, the
%               seed first (the position has the components of the frame
%               vectors; the first expdim are the domain coordinates)
%       frames  cell {nseed x 1} of [npts x m x spacedim] transported
%               frames at the tract points (at a clipped boundary point:
%               the frame at the uncut end of the last step, beyond the
%               boundary, where the data are extrapolated)
%       info    structure:
%               stop     cell {nseed x 1} of char, why each tract ended:
%                        'boundary' (left the domain, last point is the cut
%                        on the boundary), 'length' (reached smax), 'turn'
%                        (the next step would turn by more than MaxTurn,
%                        or the data's e_1 at its end is more than MaxTurn
%                        from the heading at its start), 'coast', 'exit'
%                        and 'focus' (the hold scheme: coast cap, the zone
%                        left with a drift above ExitTol, obsolete
%                        since 2026-11-23 and no longer given, or the march
%                        of MMF-4s reaching the focus of its fan),
%                        'nan' (the connection is not finite at the next
%                        step); for 'turn' and 'nan' the last point is the
%                        last admissible integration node
%               clipped  nseed x 1 logical, true when stop is 'boundary'
%               s        cell, arc length at the points
%               kappa, tau, turn
%                        cell, curvature, twist and rotation per step
%                        h*theta at the points (NaN at a clipped point)
%               drift    cell, angle between the transported e_1 arriving
%                        at a point and the data's e_1 there (modulo sign),
%                        before any re-anchoring; 0 at the seed; NaN where
%                        there is no data frame (mf = [])
%               reanchored
%                        cell, logical per point: the frame stored at the
%                        point is the data frame (re-anchored) rather than
%                        the transported one; false at the seed. Like the
%                        frame, drift and reanchored at a clipped boundary
%                        point refer to the uncut end of the last step.
%               coasted, confidence, held
%                        the hold scheme (see 'Confidence'): per point,
%                        whether the node lies in the zone (or, with
%                        'AgreeTol', is a trusted node at which the coast
%                        went on: coasted with a confidence at or above
%                        'HoldMin'), the confidence
%                        there (NaN without the scheme) and the Omega used
%                        at the node [npts x m x m] (NaN at a clipped point,
%                        empty without the scheme)
%               guided   cell, logical per point: the node lies in the zone
%                        and its frame was turned onto the guide ('Guide');
%                        false everywhere without one
%               pulled   cell, logical per point: the node coasts in the zone
%                        and its e_1 was pulled toward 'Pull'; false
%                        everywhere without it
%               spread   cell, the transverse component sigma = w_12(e_2)
%                        [+ w_13(e_3)] = div e_1 of the data's connection
%                        at the points along the direction of travel (the
%                        data's frame aligned with the carried one; the
%                        carried e_2 when mf is []): the data's value at a
%                        trusted node, the held mean of the ring or the
%                        marched value (MMF-4s) at a node in the zone; NaN
%                        at a clipped point and without the hold scheme
%               hold     the hold options (on = false without 'Confidence')
%               order, mode, twist, maxTurn, reanchorTol (the options given)
%
%   Examples
%       dom = TractDomain2D('arc');
%       mf  = diffvectomf(dom.gll.Vx, dom.gll.Vy);        % 2-D frames
%       w   = Computeconnection(mf, dom);
%       [tr, fr, info] = advanceFrame(w, mf, dom, [0.25 0; 0.5 0], [0 1], 0.01, 4);
%       plot(tr{1}(:,1), tr{1}(:,2))
%       [tr1] = advanceFrame(w, mf, dom, [0.25 0], [0 1], 0.1, 4, 'Order', 1);
%       [tr4] = advanceFrame(w, mf, dom, [0.25 0], [0 1], 0.1, 4, 'Mode', 'reanchor');
%       [trA, ~, infA] = advanceFrame(w, mf, dom, [0.25 0], [0 1], 0.1, 4, 'Mode', 'adaptive', 'ReanchorTol', 1e-3);
%       nnz(infA.reanchored{1})                           % steps at which the frame was re-anchored
%       [tr, fr, info] = advanceFrame(w, mf, dom, [0.75 0], [0 1], 0.25, 4, 'MaxTurn', Inf);
%       info.stop{1}                                      % 'boundary', 'length', 'turn' or 'nan'
%
%   Requires interpGLL.m for nodal w and mf (and TractDomain2D.m or
%   TractDomain3D.m, diffvectomf.m, Computeconnection.m to produce them).
%
%   HINEC / moving-frames tractography test domain. Created 2026-10-09;
%   'adaptive' mode and 'ReanchorTol' added 2026-10-13. The linear-curvature
%   step ('Model', 'linear', 2026-10-14) was removed on 2026-10-19; the version
%   that had it is archived as MMF4vca_old.m. Since 2026-10-20 'MaxTurn' also
%   bounds the turn of the heading as the data see it (the data's e_1 at the
%   end of a step against the heading at its start), in every mode, so that a
%   re-anchoring cannot exceed 'MaxTurn'; drift is evaluated in every mode.
%   The MMF-4h hold scheme ('Confidence' and the 'Hold*' options, 2026-10-26)
%   coasts through degenerate data on the held connection of the last
%   trusted nodes; MMF-4s ('HoldCurvature' 'march', 2026-10-30) marches the
%   curvature and the transverse component through the zone by the flatness
%   law of the planar connection instead, and info.spread was added; with
%   three frame vectors by the matrix law of the flat connection since
%   2026-11-02. 'AgreeTol' (2026-12-02): a tract coming out of the zone is
%   re-anchored only where the data agree with its heading, and coasts on
%   elsewhere. 'Guide' and 'GuideTol' (2026-12-03): inside the zone a tract
%   can follow a direction the caller reads from the data (the CSD peak
%   nearest its heading) instead of coasting on its buffer.

%% --- options --------------------------------------------------------------
order   = 4;
mode    = 'transport';
twist   = 'data';
frame0  = [];
maxTurn = 0.5;
reanchorTol = 1e-3;
% exitTol    = Inf;          % obsolete 2026-11-23: no exit test whatever 'ExitTol' is (was: the test on leaving the zone, Inf: none)
confidence = [];             % the hold scheme: confidence of the data (handle or nodal field)
holdMin    = 0.2;
seedFollow = false;          % the hold scheme: a seed in the zone reads the data until its first trusted node ('SeedFollow', 2026-12-08)
seedBorrow = [];             % 'SeedBorrow' (2026-12-08, scheme 3): heading H and curvature K borrowed from a nearby tract
seedFill   = false;          % 'SeedFillBuffer' (2026-12-10): follow from a zone seed only until the buffer is full, then coast
guideFO    = false;          % 'GuideFollowOnly' (2026-12-09, MMF-4s from every seed): the guide only for tracts following from their seed in the zone
seedHead   = [];             % 'SeedHeading' (2026-12-08): the starting direction of a seed in the zone that follows the guide
seedGrace  = 0;              % the hold scheme: arc length from the seed over which the data are read whatever the confidence ('SeedGrace', 2026-11-25)
holdK      = 3;
holdCap    = Inf;
coastMax   = Inf;
agreeTol   = Inf;            % the hold scheme: largest angle between the carried and the data's e_1 at which a tract leaving the zone is re-anchored ('AgreeTol', 2026-12-02; Inf: always)
% exitDelay  = 0;            % obsolete 2026-11-23: no coast beyond the zone's edge whatever 'ExitDelay' is
holdTwist  = 'zero';
holdCurv   = 'hold';
holdDiv    = 'zero';         % MMF-4s: the divergence term of the march
guide      = [];             % the hold scheme: a direction of the data to follow in the zone, g = guide(X, e1) ('Guide', 2026-12-03; []: none)
guideTol   = Inf;            % the hold scheme: largest angle between the carried e_1 and the guide at which it is followed ('GuideTol')
pull       = [];             % the hold scheme: a direction of the data that corrects the coast ('Pull', 2026-12-14; []: none)
pullW      = 0;              % 'PullWeight': how far e_1 is turned toward it (0: not at all)
pullTol    = 0.6;            % 'PullTol': largest angle between e_1 and the pull direction at which it pulls
if mod(numel(varargin), 2) ~= 0
    error('advanceFrame:badOptions', 'Options must come in name/value pairs.');
end
for n = 1:2:numel(varargin)
    name = varargin{n};
    val  = varargin{n+1};
    if ~ischar(name) && ~(isstring(name) && isscalar(name))
        error('advanceFrame:badOptions', 'Option names must be character vectors.');
    end
    switch lower(char(name))
        case 'order'
            if ~isnumeric(val) || ~isscalar(val) || ~any(val == [1 2 4])
                error('advanceFrame:badOptions', '''Order'' must be 1, 2 or 4.');
            end
            order = double(val);
        case 'mode'
            mode = validatestring(val, {'transport', 'reanchor', 'adaptive'}, 'advanceFrame', '''Mode''');
        case 'reanchortol'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''ReanchorTol''');
            reanchorTol = double(val);
        case 'twist'
            twist = validatestring(val, {'data', 'zero'}, 'advanceFrame', '''Twist''');
        case 'frame0'
            frame0 = double(val);
        case 'maxturn'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'positive'}, 'advanceFrame', '''MaxTurn''');
            maxTurn = double(val);
        case 'confidence'
            if ~(isempty(val) || isa(val, 'function_handle') || isnumeric(val))
                error('advanceFrame:badOptions', '''Confidence'' must be a function handle, a nodal field or [].');
            end
            confidence = val;
        case 'holdmin'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnan'}, 'advanceFrame', '''HoldMin''');
            holdMin = double(val);
        case 'seedfollow'
            if ~(islogical(val) || isnumeric(val)) || ~isscalar(val)
                error('advanceFrame:badOptions', '''SeedFollow'' must be true or false.');
            end
            seedFollow = logical(val);
        case 'seedborrow'
            seedBorrow = val;
        case 'seedfillbuffer'
            if ~(islogical(val) || isnumeric(val)) || ~isscalar(val)
                error('advanceFrame:badOptions', '''SeedFillBuffer'' must be true or false.');
            end
            seedFill = logical(val);
        case 'guidefollowonly'
            if ~(islogical(val) || isnumeric(val)) || ~isscalar(val)
                error('advanceFrame:badOptions', '''GuideFollowOnly'' must be true or false.');
            end
            guideFO = logical(val);
        case 'seedheading'
            seedHead = double(val);
        case 'seedgrace'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''SeedGrace''');
            seedGrace = double(val);
        case 'holdk'
            validateattributes(val, {'numeric'}, {'scalar', 'integer', 'positive'}, 'advanceFrame', '''HoldK''');
            holdK = double(val);
        case 'holdcap'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'positive', 'nonnan'}, 'advanceFrame', '''HoldCap''');
            holdCap = double(val);
        case 'coastmax'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''CoastMax''');
            coastMax = double(val);
        case 'agreetol'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''AgreeTol''');
            agreeTol = double(val);
        case 'exittol'                          % obsolete 2026-11-23: accepted and ignored, whatever the value
            warning('advanceFrame:obsoleteExitTol', ...
                '''ExitTol'' is obsolete and ignored: a tract leaving the zone is always re-anchored.');
            % validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''ExitTol''');
            % exitTol = double(val);
        case 'exitdelay'                        % obsolete 2026-11-23: accepted and ignored, whatever the value
            warning('advanceFrame:obsoleteExitDelay', ...
                '''ExitDelay'' is obsolete and ignored: the coast ends at the first trusted node beyond the zone.');
            % validateattributes(val, {'numeric'}, {'scalar', 'integer', 'nonnegative'}, 'advanceFrame', '''ExitDelay''');
            % exitDelay = double(val);
        case 'holdtwist'
            holdTwist = validatestring(val, {'zero', 'hold'}, 'advanceFrame', '''HoldTwist''');
        case 'holdcurvature'
            holdCurv = validatestring(val, {'hold', 'zero', 'march'}, 'advanceFrame', '''HoldCurvature''');
        case 'holddivergence'
            holdDiv = validatestring(val, {'zero', 'hold'}, 'advanceFrame', '''HoldDivergence''');
        case 'guide'
            if ~(isempty(val) || isa(val, 'function_handle'))
                error('advanceFrame:badOptions', '''Guide'' must be a function handle g = guide(X, e1) or [].');
            end
            guide = val;
        case 'guidetol'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''GuideTol''');
            guideTol = double(val);
        case 'pull'
            if ~(isempty(val) || isa(val, 'function_handle'))
                error('advanceFrame:badOptions', '''Pull'' must be a function handle g = pull(X, e1) or [].');
            end
            pull = val;
        case 'pullweight'
            validateattributes(val, {'numeric'}, {'scalar', 'real', '>=', 0, '<=', 1}, 'advanceFrame', '''PullWeight''');
            pullW = double(val);
        case 'pulltol'
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'nonnegative', 'nonnan'}, 'advanceFrame', '''PullTol''');
            pullTol = double(val);
        otherwise
            error('advanceFrame:badOptions', 'Unknown option ''%s''.', char(name));
    end
end
validateattributes(seeds, {'numeric'}, {'2d', 'real', 'finite', 'nonempty'}, 'advanceFrame', 'seeds');
validateattributes(h,     {'numeric'}, {'scalar', 'real', 'positive', 'finite'}, 'advanceFrame', 'h');
validateattributes(smax,  {'numeric'}, {'scalar', 'real', 'positive', 'finite'}, 'advanceFrame', 'smax');
seeds  = double(seeds);
nseed  = size(seeds, 1);
expdim = size(seeds, 2);

%% --- the data: connection and frames as functions of the position ----------
if isa(w, 'function_handle')
    evalW = w;
elseif isnumeric(w) && any(ndims(w) == [7 9])
    gdim = (ndims(w) - 3) / 2;                   % 2: [N+1 N+1 Nx Ny m m 2], 3: [N+1 N+1 N+1 Nx Ny Nz m m 3]
    if size(w, ndims(w)) ~= expdim || gdim ~= expdim
        error('advanceFrame:badConnection', ...
            'w is the nodal connection of a %d-D domain with %d differentiation directions, but the seeds have %d coordinates.', ...
            gdim, size(w, ndims(w)), expdim);
    end
    if gdim == 2
        evalW = @(X) interpGLL(w, dom, X(:,1), X(:,2));
    else
        evalW = @(X) interpGLL(w, dom, X(:,1), X(:,2), X(:,3));
    end
else
    error('advanceFrame:badConnection', ...
        ['w must be the nodal connection [N+1 N+1 Nx Ny m m 2] or [N+1 N+1 N+1 Nx Ny Nz m m 3] ' ...
         'or a function handle.']);
end
if isa(mf, 'function_handle')
    evalMF = @(X) orthonormalize(mf(X));
elseif isnumeric(mf) && any(ndims(mf) == [6 8])
    gdim = (ndims(mf) - 2) / 2;                  % 2: [N+1 N+1 Nx Ny m spacedim], 3: [N+1 N+1 N+1 Nx Ny Nz m spacedim]
    if gdim ~= expdim
        error('advanceFrame:badFrames', ...
            'mf is the nodal frame field of a %d-D domain, but the seeds have %d coordinates.', gdim, expdim);
    end
    if gdim == 2
        evalMF = @(X) orthonormalize(interpGLL(mf, dom, X(:,1), X(:,2)));
    else
        evalMF = @(X) orthonormalize(interpGLL(mf, dom, X(:,1), X(:,2), X(:,3)));
    end
elseif isempty(mf)
    evalMF = [];
else
    error('advanceFrame:badFrames', ...
        ['mf must be the nodal frames [N+1 N+1 Nx Ny m spacedim] or [N+1 N+1 N+1 Nx Ny Nz m spacedim], ' ...
         'a function handle, or [].']);
end
if isempty(evalMF) && isempty(frame0)
    error('advanceFrame:noFrames', 'Give the data frames mf or the seed frames ''Frame0''.');
end
if isa(confidence, 'function_handle')
    evalCL = confidence;
elseif isnumeric(confidence) && ~isempty(confidence)
    gdim = ndims(confidence) / 2;                % 2: [N+1 N+1 Nx Ny], 3: [N+1 N+1 N+1 Nx Ny Nz]
    if gdim ~= expdim
        error('advanceFrame:badOptions', ...
            '''Confidence'' is a nodal field of a %d-D domain, but the seeds have %d coordinates.', gdim, expdim);
    end
    if gdim == 2
        evalCL = @(X) interpGLL(confidence, dom, X(:,1), X(:,2));
    else
        evalCL = @(X) interpGLL(confidence, dom, X(:,1), X(:,2), X(:,3));
    end
else
    evalCL = [];
end
useHold = ~isempty(evalCL);
useGuide = ~isempty(guide);                           % 'Guide' (2026-12-03): the tract follows a direction of the data in the zone
usePull  = ~isempty(pull) && pullW > 0;               % 'Pull' (2026-12-14): the coast is turned part of the way toward a direction of the data
if usePull && ~useHold
    error('advanceFrame:badOptions', '''Pull'' belongs to the hold scheme: give ''Confidence'' as well.');
end
if useGuide && ~useHold
    error('advanceFrame:badOptions', '''Guide'' belongs to the hold scheme: give ''Confidence'' as well.');
end
if seedFill && ~seedFollow
    error('advanceFrame:badOptions', '''SeedFillBuffer'' needs ''SeedFollow''.');
end
if guideFO && ~(useGuide && seedFollow)
    error('advanceFrame:badOptions', '''GuideFollowOnly'' needs ''Guide'' and ''SeedFollow''.');
end
if seedFollow && seedGrace > 0
    error('advanceFrame:badOptions', '''SeedFollow'' and ''SeedGrace'' > 0 do not go together: give one of them.');
end
liftCL  = [];                                         % 'SeedGrace': the confidence with finite values below the floor raised to it
if useHold && seedGrace > 0
    liftCL = @(X) graceLift(evalCL(X), holdMin);
end
if any(strcmp(mode, {'reanchor', 'adaptive'})) && isempty(evalMF)
    error('advanceFrame:noFrames', '''Mode'', ''%s'' needs the data frames mf.', mode);
end
lims = [dom.xlim(:).'; dom.ylim(:).'];
if isfield(dom, 'zlim') && ~isempty(dom.zlim)
    lims = [lims; dom.zlim(:).'];
end
if size(lims, 1) < expdim
    error('advanceFrame:badDomain', 'dom must give the extent of all %d coordinates.', expdim);
end
lims = lims(1:expdim, :);

%% --- seed frames -----------------------------------------------------------
if isempty(frame0)
    E = evalMF(seeds);                           % [nseed x m x spacedim]
    m        = size(E, 2);
    spacedim = size(E, 3);
    validateattributes(dir0, {'numeric'}, {'2d', 'real', 'finite'}, 'advanceFrame', 'dir0');
    if size(dir0, 2) ~= spacedim || ~any(size(dir0, 1) == [1 nseed])
        error('advanceFrame:badDirection', ...
            'dir0 must be [1 x %d] or [%d x %d].', spacedim, nseed, spacedim);
    end
    if size(dir0, 1) == 1
        dir0 = dir0(ones(nseed, 1), :);
    end
    sgn = sign(sum(reshape(E(:,1,:), nseed, spacedim) .* double(dir0), 2));
    sgn(sgn == 0) = 1;
    E(:,1,:) = sgn .* E(:,1,:);                  % flip e_1 and e_2 together:
    E(:,2,:) = sgn .* E(:,2,:);                  % the frame stays right-handed
else
    if ndims(frame0) == 2
        frame0 = reshape(frame0, [1 size(frame0)]);
        frame0 = frame0(ones(nseed, 1), :, :);
    end
    if size(frame0, 1) ~= nseed
        error('advanceFrame:badFrame0', '''Frame0'' must be [m x spacedim] or [nseed x m x spacedim].');
    end
    E        = orthonormalize(frame0);
    m        = size(E, 2);
    spacedim = size(E, 3);
end
if spacedim < expdim
    error('advanceFrame:badFrames', ...
        'The frame vectors have %d components but the seeds %d coordinates.', spacedim, expdim);
end
if m < 2 || m > 3 || m > spacedim
    error('advanceFrame:badFrames', 'There must be 2 or 3 frame vectors (m = %d, spacedim = %d).', m, spacedim);
end
dropTwist = strcmp(twist, 'zero') && m == 3;
useGauge  = ~isempty(evalMF);
omegaFcn  = @(X, E) connectionMatrix(X, E, evalW, evalMF, useGauge, expdim, m, dropTwist);
marchHold = useHold && strcmp(holdCurv, 'march');    % MMF-4s
if marchHold && m == 3 && (~dropTwist || strcmp(holdTwist, 'hold') || strcmp(holdDiv, 'hold'))
    error('advanceFrame:badOptions', ['''HoldCurvature'' ''march'' (MMF-4s) with 3 frame vectors needs a rotation-minimizing ' ...
        'frame and the divergence term zero: use ''Twist'' ''zero''; ''HoldTwist'' and ''HoldDivergence'' ''hold'' are not defined for it.']);
end
holdDivOn = marchHold && strcmp(holdDiv, 'hold');
if holdDivOn && isempty(evalMF)
    error('advanceFrame:badOptions', '''HoldDivergence'' ''hold'' needs the data frames mf.');
end
uMin     = 0.1;                                       % MMF-4s: the coast stops ('focus') where u falls below this (kappa_0/kappa for m = 2, det U for m = 3)
sigmaFcn = @(X, E) transverseOf(X, E, evalW, evalMF, expdim, m, h, holdDivOn, evalCL, holdMin);

%% --- march all seeds together ------------------------------------------------
X = [seeds, zeros(nseed, spacedim - expdim)];
tracts  = cell(nseed, 1);
frames  = cell(nseed, 1);
kappa   = cell(nseed, 1);
tau     = cell(nseed, 1);
turn    = cell(nseed, 1);
drift   = cell(nseed, 1);                   % heading drift of the transported frame per point
reanch  = cell(nseed, 1);                   % whether the stored frame was re-anchored to the data
stop    = repmat({'length'}, nseed, 1);
coasted = cell(nseed, 1);                   % hold scheme: the node is in the degenerate zone
confid  = cell(nseed, 1);                   % hold scheme: confidence at the points
held    = cell(nseed, 1);                   % hold scheme: the Omega used at the node [npts x m x m]
hbuf    = NaN(nseed, holdK, m, m);          % hold scheme: the last holdK trusted connections (ring)
sbuf    = NaN(nseed, holdK, m - 1, m - 1);  % hold scheme: the transverse block of the connection at the ring's nodes (m = 2: sigma)
dbuf    = NaN(nseed, holdK);                % MMF-4s: the divergence term D = div(kappa e_2) at the ring's nodes
abuf    = NaN(nseed, holdK);                % hold scheme: the arc length of the ring's nodes
spread  = cell(nseed, 1);                   % the transverse component used at the nodes
hcount  = zeros(nseed, 1);
coast   = zeros(nseed, 1);                  % consecutive steps started in the zone
disag   = false(nseed, 1);                  % hold scheme: the tract coasts on at a trusted node whose data disagree with its heading ('AgreeTol', 2026-12-02)
guided  = cell(nseed, 1);                   % 'Guide' (2026-12-03): the node lies in the zone and its frame was turned onto the guide
guidedN = false(nseed, 1);                  % 'Guide': the current node of the tract is guided
pulled  = cell(nseed, 1);                   % 'Pull' (2026-12-14): the node coasts in the zone and its e_1 was pulled toward the pull direction
useSH   = ~isempty(seedHead);               % 'SeedHeading' (scheme 1 of MMF-4c): follow rows try the guide first
% grace   = zeros(nseed, 1);                % steps of coast left beyond the zone's edge ('ExitDelay', obsolete 2026-11-23)
if useHold
    c0 = evalCL(X(:, 1:expdim));
else
    c0 = NaN(nseed, 1);
end
follow = useHold & seedFollow & isfinite(c0(:)) & ~(c0(:) >= holdMin);   % 'SeedFollow': the tract reads the data until its first trusted node
for k = 1:nseed
    tracts{k} = X(k, :);
    frames{k} = E(k, :, :);
    drift{k}  = 0;
    reanch{k} = false;
    confid{k} = c0(k);
    coasted{k} = useHold && ~(c0(k) >= holdMin) && ~(seedGrace > 0 && isfinite(c0(k))) && ~follow(k);   % no data (NaN) counts as the zone (2026-11-24); the seed is in the grace ('SeedGrace')
    guided{k}  = false;                                 % a seed is never guided: its heading is the caller's
    pulled{k}  = false;                                 % nor pulled
end
if ~isempty(seedHead)                       % 'SeedHeading': a seed in the zone that starts on the guide's direction
    if ~(seedFollow && useGuide)
        error('advanceFrame:badOptions', '''SeedHeading'' needs ''SeedFollow'' and ''Guide''.');
    end
    if size(seedHead, 1) ~= nseed || size(seedHead, 2) ~= spacedim
        error('advanceFrame:badOptions', '''SeedHeading'' must be [nseed x %d].', spacedim);
    end
    hasH = find(follow & all(isfinite(seedHead), 2));
    for k = reshape(hasH, 1, [])
        E(k, :, :) = turnOnto(E(k, :, :), seedHead(k, :));
        frames{k}  = E(k, :, :);
    end
    guidedN(hasH) = true;
end
if ~isempty(seedBorrow) && useHold          % 'SeedBorrow': start in the zone on a borrowed heading and buffer
    hasB = find(all(isfinite(seedBorrow.H), 2) & all(isfinite(seedBorrow.K), 2));
    for k = reshape(hasB, 1, [])
        E(k, :, :) = turnOnto(E(k, :, :), seedBorrow.H(k, :));
        frames{k}  = E(k, :, :);
        Om = zeros(m, m);
        for j = 2:m
            w = reshape(E(k, j, :), 1, []) * seedBorrow.K(k, :)';
            Om(1, j) = w;  Om(j, 1) = -w;
        end
        hbuf(k, 1, :, :) = Om;  abuf(k, 1) = 0;  hcount(k) = 1;
        follow(k) = false;
        coasted{k} = ~(c0(k) >= holdMin);
    end
    guidedN(hasB) = useGuide;
end
active = true(nseed, 1);
nstep  = ceil(smax / h);
for n = 1:nstep
    idx = find(active);
    if isempty(idx)
        break
    end
    Xa = X(idx, :);
    Ea = E(idx, :, :);
    fo = false(numel(idx), 1);                  % MMF-4s: rows whose coast reaches the focus of its fan
    if useHold
        sA = (n - 1) * h;                       % arc length of the step's start node
        gC = -Inf;                              % 'SeedGrace': the stages at abscissa c <= gC of the step lie in the grace
        if ~isempty(liftCL), gC = (seedGrace - sA) / h; end
        endGrace = gC >= 1 - 1e-9;              % the end node in the grace
        fR = follow(idx);                       % 'SeedFollow': rows still reading the data from their seed in the zone
        fL = fR & ~guidedN(idx);                % of those, the rows that read the data (not on the guide: 'SeedHeading')
        stepLift = liftCL;
        if any(fL)                              % their stages read the confidence lifted to the floor: the data's connection (MMF-4a)
            stepLift = @(Xs) liftRows(evalCL(Xs), fL, holdMin);  gC = Inf;
        end
        [sgM, dvM, blM] = sigmaFcn(Xa, Ea);     % the data's transverse component (and block, divergence term) at the start nodes
        graceLow = false(numel(idx), 1);        % 'SeedGrace': start nodes in the grace whose own confidence is untrusted (2026-11-25)
        if gC >= -1e-9, cA = evalCL(Xa(:, 1:expdim)); graceLow = ~(cA(:) >= holdMin); end
        [Om0, bl0, dv0, sb0, sg0] = ringMeans(hbuf(idx, :, :, :), sbuf(idx, :, :, :), dbuf(idx, :), abuf(idx, :), hcount(idx), m, holdTwist, holdCurv);
        if marchHold                            % the connection prescribed along the coast, stage by stage
            holdOm = @(c) marchedOmega(Om0, bl0, dv0, sA + c * h - sb0, uMin);
            [~, sgS] = marchedOmega(Om0, bl0, dv0, sA - sb0, uMin);           % sigma marched to the start node
            [~, ~, uE] = marchedOmega(Om0, bl0, dv0, sA + h - sb0, uMin);     % u at the end node
        else
            holdOm = Om0;  sgS = sg0;  uE = ones(numel(idx), 1);
        end
        gS = false(numel(idx), 1);              % 'Guide' (2026-12-03): rows whose step takes the connection of the guide
        if useGuide
            rG = find(guidedN(idx));            % the start node follows the guide
            if ~isempty(rG)                     % in the zone its step takes the connection of the guide, not the buffer's,
                [OmG, okG] = guideOmega(Xa(rG, :), Ea(rG, :, :), h, guide, guideTol, expdim, m);
                rG = rG(okG);                   % where the guide reaches X + h e_1; elsewhere the step coasts as before
                gS(rG) = true;
                if ~isempty(rG)
                    if marchHold
                        marchOm = holdOm;
                        holdOm  = @(c) putRows(marchOm(c), rG, OmG(okG, :, :));
                    else
                        holdOm(rG, :, :) = OmG(okG, :, :);
                    end
                end
            end
        end
        forcedS = disag(idx);                   % rows whose coast goes on in trusted data that disagree with their heading ('AgreeTol', 2026-12-02; 'ExitDelay', which forced rows too, is obsolete since 2026-11-23)
        % forcedS = grace(idx) > 0;             % rows still coasting beyond the zone's edge ('ExitDelay')
        [Xn, En, Om1, maxRot, zoneS] = lieStep(Xa, Ea, h, order, omegaFcn, evalCL, holdMin, holdOm, expdim, forcedS, stepLift, gC);
        zoneD = zoneS;                          % the start node coasts, by the confidence or held by 'AgreeTol' (counts towards 'CoastMax')
        % zoneD = zoneS & ~forcedS;             % 'ExitDelay': the start node is degenerate by the confidence
        cE = evalCL(Xn(:, 1:expdim));           % confidence at the end of the step
        zoneC = ~(cE >= holdMin);               % the end node is degenerate by the confidence, or has no data (2026-11-24)
        if endGrace, zoneC = ~isfinite(cE); end % in the grace ('SeedGrace'): only no data is untrusted
        if any(fR)                              % 'SeedFollow': only no data is untrusted, and the follow ends at the first trusted node
            if ~useSH, zoneC(fR) = ~isfinite(cE(fR)); end   % with the guide: the zone by the confidence, the guide tried first (below)
            follow(idx(fR & cE(:) >= holdMin)) = false;
        end
        zoneE = zoneC;                          % the end node coasts where it is degenerate ('ExitDelay' obsolete 2026-11-23)
        % g = grace(idx);                       % 'ExitDelay': the coast goes on beyond the zone's edge
        % g(zoneS & ~zoneC & g == 0) = exitDelay + 1;    % the edge is reached: exitDelay more steps of coast
        % g = max(g - 1, 0);                    % one of them spent
        % g(zoneC) = 0;                         % back in the degenerate zone
        % grace(idx) = g;
        % zoneE = zoneC | g > 0;                % the end node still coasts
        sgS(~zoneS) = sgM(~zoneS);              % the transverse component used at the start node: the data's where trusted
    else
        [Xn, En, Om1, maxRot] = lieStep(Xa, Ea, h, order, omegaFcn);
        zoneS = false(numel(idx), 1);  zoneE = zoneS;  zoneD = zoneS;  cE = NaN(numel(idx), 1);
        sgS = NaN(numel(idx), 1);  gS = zoneS;  fR = zoneS;  fL = zoneS;
    end
    Eb = En;                                    % the transported frames, before any re-anchoring
    dr = NaN(numel(idx), 1);                    % drift of the transported heading at Xn
    dt = NaN(numel(idx), 1);                    % turn of the heading over the step as the data see it
    re = false(numel(idx), 1);                  % rows whose frame is re-anchored at Xn
    heldOn = false(numel(idx), 1);              % rows whose coast goes on at Xn, a trusted node whose data disagree with the heading ('AgreeTol')
    % ex = false(numel(idx), 1);                % rows leaving the zone with a drift above the tolerance (obsolete 2026-11-23)
    if ~isempty(evalMF)
        Et = evalMF(Xn(:, 1:expdim));           % the data frame at the end of the step
        dr = headingAngle(En, Et);              % transported e_1 at Xn against the data's e_1 there
        dt = headingAngle(Ea, Et);              % e_1 at the start of the step against the data's e_1 at its end
        switch mode
            case 'reanchor',  re = isfinite(dr);            % after every step (where there is a data frame)
            case 'adaptive',  re = dr >= reanchorTol;       % only where the heading has drifted
        end
        if useHold && ~strcmp(mode, 'transport')
            leaving = (zoneS | forcedS) & ~zoneE;   % back in trusted data: re-anchor, whatever the drift
            if isfinite(agreeTol)                   % 'AgreeTol' (2026-12-02): only where the data agree with the heading;
                heldOn = leaving & ~(dr <= agreeTol);   % elsewhere the coast goes on: the node coasts, it is not re-anchored
                zoneE(heldOn) = true;               % and does not enter the buffer, and the next step is held at every stage
                leaving(heldOn) = false;
            end
            re(leaving) = isfinite(dr(leaving));    % the exit test of 'ExitTol' is obsolete (2026-11-23):
            % re(leaving) = isfinite(dr(leaving)) & dr(leaving) <= exitTol;
            % ex(leaving) = dr(leaving) > exitTol;
            re(zoneE) = false;                  % never in the zone
        end
        En = reanchorRows(En, Et, re);
    end
    if useHold
        disag(idx) = heldOn;                    % 'AgreeTol': these rows start their next step held
        fo = marchHold & zoneE & uE < uMin;     % after 'AgreeTol', whose nodes coast on as well
    end
    [ka, ta, th] = curvatureTwist(Om1, m);
    gE = false(numel(idx), 1);                  % 'Guide' (2026-12-03): rows whose end node follows the guide
    if useGuide
        rowsG = find(zoneE & (~guideFO | follow(idx)));   % the nodes of the zone: by the confidence, without data, or held by 'AgreeTol' ('GuideFollowOnly': of the tracts still following from their seed)
        if ~isempty(rowsG)
            a = reshape(En(rowsG, 1, :), numel(rowsG), spacedim);
            [g, okg] = guideAt(guide, Xn(rowsG, 1:expdim), a, guideTol);
            for q = reshape(find(okg), 1, [])
                En(rowsG(q), :, :) = turnOnto(En(rowsG(q), :, :), g(q, :));             % e_1 onto the guide by the smallest rotation
            end
            gE(rowsG(okg)) = true;
        end
        if useSH && any(fR)                     % 'SeedFollow' with the guide: a node of the zone without a guide reads the data
            rD = fR & zoneE & ~gE & isfinite(cE(:)) & follow(idx);
            if any(rD)
                zoneE(rD) = false;  fo(rD) = false;
                if ~isempty(evalMF), En = reanchorRows(En, Et, rD & isfinite(dr)); end
            end
        end
        guidedN(idx) = gE;
        fo = fo & ~gE;                          % a guided node does not rely on the march: no 'focus' stop there
    end
    pE = false(numel(idx), 1);                  % 'Pull' (2026-12-14): rows whose coasting end node is pulled toward the pull direction
    if usePull
        rowsP = find(zoneE & ~gE & ~(fR & follow(idx)));   % the nodes that coast on the buffer (not guided, not following from their seed)
        if ~isempty(rowsP)
            a = reshape(En(rowsP, 1, :), numel(rowsP), spacedim);
            a = a ./ sqrt(sum(a .^ 2, 2));
            [g, okp] = guideAt(pull, Xn(rowsP, 1:expdim), a, pullTol);
            for q = reshape(find(okp), 1, [])
                d = (1 - pullW) * a(q, :) + pullW * g(q, :);
                if norm(d) > 1e-12
                    En(rowsP(q), :, :) = turnOnto(En(rowsP(q), :, :), d);   % e_1 part of the way onto g; the buffer is untouched
                end
            end
            pE(rowsP(okp)) = true;
        end
    end
    for q = 1:numel(idx)
        k = idx(q);
        kappa{k}(end+1, 1) = ka(q);                                    %#ok<AGROW>
        tau{k}(end+1, 1)   = ta(q);                                    %#ok<AGROW>
        turn{k}(end+1, 1)  = h * th(q);                                %#ok<AGROW>
        if useHold
            held{k}(end+1, :, :) = Om1(q, :, :);                       %#ok<AGROW>
            spread{k}(end+1, 1) = sgS(q);                              %#ok<AGROW>
            if zoneD(q) && ~gS(q)                                      % consecutive steps started in the degenerate zone,
                coast(k) = coast(k) + 1;                               % or held by 'AgreeTol' beyond it; not a step that takes the connection of the guide ('Guide'), which does not coast blind
            else                                                       % (the steps of 'ExitDelay', obsolete, neither counted nor reset)
                coast(k) = 0;
            end
            fillS = seedFill && fR(q) && follow(k);                    % 'SeedFillBuffer': a step following from the seed, still in the zone
            if ((~zoneS(q) && ~forcedS(q) && ~fR(q)) || fillS) && isfinite(maxRot(q)) && th(q) <= holdCap   % a trusted node enters the ring (not one read by 'SeedFollow', unless 'SeedFillBuffer')
                slot = mod(hcount(k), holdK) + 1;
                hbuf(k, slot, :, :) = Om1(q, :, :);
                sbuf(k, slot, :, :) = blM(q, :, :);  dbuf(k, slot) = dvM(q);  abuf(k, slot) = sA;
                if graceLow(q) || fillS, sbuf(k, slot, :, :) = NaN; end   % a grace node in the untrusted region, or a followed step in the zone, gives no sigma
                hcount(k) = hcount(k) + 1;
                if fillS && hcount(k) >= holdK                           % 'SeedFillBuffer': the buffer is full: the follow ends, the tract coasts on it
                    follow(k) = false;  guidedN(k) = false;
                end
            end
        end
        if ~isfinite(maxRot(q))                                        % the step is not taken:
            stop{k}   = 'nan';                                         % connection not finite
            active(k) = false;
        elseif maxRot(q) > maxTurn                                     % the step is not taken:
            stop{k}   = 'turn';                                        % too large a rotation
            active(k) = false;
        elseif ~zoneE(q) && dt(q) > maxTurn                            % the step is not taken: the data's
            stop{k}   = 'turn';                                        % e_1 at its end is more than MaxTurn
            active(k) = false;                                         % from the heading at its start
        elseif useHold && coast(k) > coastMax                          % the step is not taken: coasted too long
            stop{k}   = 'coast';
            active(k) = false;
        % elseif ex(q)                                                 % obsolete 2026-11-23 ('ExitTol'): the step
        %     stop{k}   = 'exit';                                      % was not taken, the coast had
        %     active(k) = false;                                       % left the bundle
        elseif fo(q)                                                   % the step is not taken: the march of
            stop{k}   = 'focus';                                       % MMF-4s reaches the focus of its fan
            active(k) = false;
        elseif all(Xn(q, 1:expdim) >= lims(:, 1).' & Xn(q, 1:expdim) <= lims(:, 2).')
            tracts{k}(end+1, :)    = Xn(q, :);                         %#ok<AGROW>
            frames{k}(end+1, :, :) = En(q, :, :);                      %#ok<AGROW>
            drift{k}(end+1, 1)  = dr(q);                               %#ok<AGROW>
            reanch{k}(end+1, 1) = re(q);                               %#ok<AGROW>
            if useHold
                coasted{k}(end+1, 1) = zoneE(q);                       %#ok<AGROW>
                confid{k}(end+1, 1)  = cE(q);                          %#ok<AGROW>
                guided{k}(end+1, 1)  = gE(q);                          %#ok<AGROW>
                pulled{k}(end+1, 1)  = pE(q);                          %#ok<AGROW>
            end
            X(k, :)    = Xn(q, :);
            E(k, :, :) = En(q, :, :);
        else                                                           % leaves the domain
            tracts{k}(end+1, :)    = clipToBoundary(X(k, :), Xn(q, :), lims, expdim);   %#ok<AGROW>
            frames{k}(end+1, :, :) = En(q, :, :);                      %#ok<AGROW>
            drift{k}(end+1, 1)  = dr(q);                               %#ok<AGROW>
            reanch{k}(end+1, 1) = re(q);                               %#ok<AGROW>
            if useHold
                coasted{k}(end+1, 1) = zoneE(q);                       %#ok<AGROW>
                confid{k}(end+1, 1)  = cE(q);                          %#ok<AGROW>
                guided{k}(end+1, 1)  = gE(q);                          %#ok<AGROW>
                pulled{k}(end+1, 1)  = pE(q);                          %#ok<AGROW>
            end
            kappa{k}(end+1, 1) = NaN;                                  %#ok<AGROW>
            tau{k}(end+1, 1)   = NaN;                                  %#ok<AGROW>
            turn{k}(end+1, 1)  = NaN;                                  %#ok<AGROW>
            if useHold
                held{k}(end+1, :, :) = NaN;                            %#ok<AGROW>
                spread{k}(end+1, 1) = NaN;                             %#ok<AGROW>
            end
            stop{k}   = 'boundary';
            active(k) = false;
        end
    end
    if useHold && m == 3 && any(re)             % the ring follows the frame onto the re-anchored normal plane
        rows = idx(re);
        [hbuf(rows, :, :, :), sbuf(rows, :, :, :)] = turnRing(hbuf(rows, :, :, :), sbuf(rows, :, :, :), En(re, :, :), Eb(re, :, :));
    end
end
% curvature, twist and turn at the last node of the tracts that reached smax
idx = find(active);
if ~isempty(idx)
    OmL = omegaFcn(X(idx, :), E(idx, :, :));
    sgL = NaN(numel(idx), 1);
    if useHold                                  % the held (or marched) connection where the last node is in the zone
        cL = evalCL(X(idx, 1:expdim));
        zL = ~(cL >= holdMin) | disag(idx);     % no data counts as the zone (2026-11-24); a node held by 'AgreeTol' coasts too; ('ExitDelay' obsolete 2026-11-23)
        % zL = isfinite(cL) & (cL < holdMin | grace(idx) > 0);
        sgL = sigmaFcn(X(idx, :), E(idx, :, :));
        [Om0, bl0, dv0, sb0, sg0] = ringMeans(hbuf(idx, :, :, :), sbuf(idx, :, :, :), dbuf(idx, :), abuf(idx, :), hcount(idx), m, holdTwist, holdCurv);
        if marchHold
            [holdOm, sgH] = marchedOmega(Om0, bl0, dv0, nstep * h - sb0, uMin);
        else
            holdOm = Om0;  sgH = sg0;
        end
        OmL(zL, :, :) = holdOm(zL, :, :);
        sgL(zL) = sgH(zL);
    end
    [ka, ta, th] = curvatureTwist(OmL, m);
    for q = 1:numel(idx)
        k = idx(q);
        kappa{k}(end+1, 1) = ka(q);                                    %#ok<AGROW>
        tau{k}(end+1, 1)   = ta(q);                                    %#ok<AGROW>
        turn{k}(end+1, 1)  = h * th(q);                                %#ok<AGROW>
        if useHold
            held{k}(end+1, :, :) = OmL(q, :, :);                       %#ok<AGROW>
            spread{k}(end+1, 1) = sgL(q);                              %#ok<AGROW>
        end
    end
end
if ~useHold
    spread  = cellfun(@(P) NaN(size(P, 1), 1), tracts, 'UniformOutput', false);
    confid  = spread;
    coasted = cellfun(@(P) false(size(P, 1), 1), tracts, 'UniformOutput', false);
    guided  = coasted;
    pulled  = coasted;
end

info = struct();
info.stop    = stop;
info.clipped = strcmp(stop, 'boundary');
info.s       = cell(nseed, 1);
for k = 1:nseed
    npts = size(tracts{k}, 1);
    s = h * (0:npts-1).';
    if info.clipped(k) && npts > 1              % the cut point: chord length of the last piece
        s(end) = s(end-1) + norm(tracts{k}(end, :) - tracts{k}(end-1, :));
    end
    info.s{k} = s;
end
info.kappa   = kappa;
info.tau     = tau;
info.turn    = turn;
info.drift      = drift;
info.reanchored = reanch;
info.coasted    = coasted;
info.confidence = confid;
info.held       = held;
info.guided     = guided;
info.pulled     = pulled;
info.spread     = spread;
% info.hold.exitTol and info.hold.exitDelay: left out since 2026-11-23 ('ExitTol' and 'ExitDelay' obsolete)
info.hold       = struct('on', useHold, 'holdMin', holdMin, 'holdK', holdK, 'holdCap', holdCap, ...
                         'coastMax', coastMax, 'agreeTol', agreeTol, 'holdTwist', holdTwist, 'holdCurvature', holdCurv, 'holdDivergence', holdDiv, ...
                         'guide', useGuide, 'guideTol', guideTol);
info.order   = order;
info.mode    = mode;
info.twist   = twist;
info.maxTurn = maxTurn;
info.reanchorTol = reanchorTol;
end

% =========================================================================
function [Xn, En, Om1, maxRot, zone1] = lieStep(X, E, h, order, omegaFcn, evalCL, holdMin, holdOm, expdim, forced, liftCL, gC)
% One step of the Lie group integrator for the pose (X, E) with the
% exponential poseExp; Om1 is Omega at the start of the step and maxRot
% the largest rotation h*theta over the stages of the step (NaN when the
% connection is not finite at some stage; such an Omega is replaced by
% zero so that the remaining stages stay finite, and the caller rejects
% the step). With the hold scheme (evalCL and holdOm given) a stage whose
% confidence is below holdMin uses the held connection holdOm of its tract
% instead of the data - an array [n x m x m], or (MMF-4s) a function of the
% stage's abscissa c in [0, 1] along the step returning that array, the
% connection prescribed along the coast; the rows forced (logical: 'AgreeTol',
% and the obsolete 'ExitDelay') coast at every stage whatever the finite
% confidence; zone1 flags the tracts whose start node is such.
if nargin < 6
    evalCL = [];  holdMin = NaN;  holdOm = [];  expdim = size(X, 2);
end
if nargin < 10, forced = false(size(X, 1), 1); end
if nargin < 12 || isempty(liftCL), liftCL = evalCL; gC = -Inf; end   % 'SeedGrace': the stages at abscissa c <= gC read the lifted confidence
if isa(holdOm, 'function_handle'), heldAt = holdOm; else, heldAt = @(c) holdOm; end
clAt  = @(c) pickCL(c <= gC + 1e-9, liftCL, evalCL);
stage = @(Xs, Es, c) stageOmega(Xs, Es, omegaFcn, clAt(c), holdMin, heldAt(c), expdim, forced);
[Om1, bad, th, zone1] = stage(X, E, 0);
rates = th;
switch order
    case 1                                      % Lie-Euler: Omega frozen
        [Xn, En] = poseExp(X, E, Om1, 1, h);
    case 2                                      % exponential midpoint rule
        [X2, E2] = poseExp(X, E, Om1, 1, h / 2);
        [Om2, b2, r2] = stage(X2, E2, 1/2);
        bad = bad | b2;  rates = [rates, r2];
        [Xn, En] = poseExp(X, E, Om2, 1, h);
    case 4                                      % CF4 (Celledoni, Marthinsen & Owren 2003)
        [X2, E2] = poseExp(X, E, Om1, 1, h / 2);
        [Om2, b2, r2] = stage(X2, E2, 1/2);
        [X3, E3] = poseExp(X, E, Om2, 1, h / 2);
        [Om3, b3, r3] = stage(X3, E3, 1/2);
        [X4, E4] = poseExp(X2, E2, Om3 - Om1 / 2, 1/2, h);
        [Om4, b4, r4] = stage(X4, E4, 1);
        bad = bad | b2 | b3 | b4;  rates = [rates, r2, r3, r4];
        [Xn, En] = poseExp(X,  E,  (3*Om1 + 2*Om2 + 2*Om3 -   Om4) / 12, 1/2, h);
        [Xn, En] = poseExp(Xn, En, ( -Om1 + 2*Om2 + 2*Om3 + 3*Om4) / 12, 1/2, h);
end
maxRot = h * max(rates, [], 2);
%maxRot(bad) = NaN;
end

function f = pickCL(inGrace, liftCL, evalCL)
% the confidence of a stage: lifted in the grace of the seed ('SeedGrace')
if inGrace, f = liftCL; else, f = evalCL; end
end

function c = liftRows(c, rows, holdMin)
% 'SeedFollow': the confidence of the given rows with finite values below the floor raised to it
c = c(:);
c(rows(:) & isfinite(c) & c < holdMin) = holdMin;
end

function c = graceLift(c, holdMin)
% 'SeedGrace': a finite confidence below the floor raised to it (trusted); no data (NaN) stays untrusted
c(isfinite(c) & c < holdMin) = holdMin;
end

function [Om, bad, th, zone] = stageOmega(X, E, omegaFcn, evalCL, holdMin, holdOm, expdim, forced)
% The connection at a stage: from the data, or the held one of the tract
% where the confidence of the data is below holdMin (hold scheme) or the
% tract still coasts beyond the zone's edge (forced: 'AgreeTol', and the
% obsolete 'ExitDelay'), the data not being read there. A non-finite confidence is no data, which counts as
% the zone (2026-11-24): the held connection is used there too.
zone = false(size(X, 1), 1);
if ~isempty(evalCL)
    c = evalCL(X(:, 1:expdim));
    zone = ~(c(:) >= holdMin) | forced(:);   % no data (NaN) counts as the zone (2026-11-24)
end
if any(zone)
    Om = holdOm;
    if ~all(zone)
        Om(~zone, :, :) = omegaFcn(X(~zone, :), E(~zone, :, :));
    end
else
    Om = omegaFcn(X, E);
end
[Om, bad, th] = finiteOmega(Om);
end

function Om = heldOmega(hbuf, hcount, m, holdTwist, holdCurv)
% The held connection of every tract: the mean of its ring of trusted
% connections (zero before the first one), with the twist zeroed or kept
% and the curvature kept or zeroed.
n  = size(hbuf, 1);
Om = zeros(n, m, m);
has = hcount > 0;
if any(has)
    Om(has, :, :) = reshape(mean(hbuf(has, :, :, :), 2, 'omitnan'), nnz(has), m, m);
end
if strcmp(holdCurv, 'zero')
    Om(:, 1, :) = 0;  Om(:, :, 1) = 0;
end
if m == 3 && strcmp(holdTwist, 'zero')
    Om(:, 2, 3) = 0;  Om(:, 3, 2) = 0;
end
Om(~isfinite(Om)) = 0;
end

function [Om, bl, dv, sb, sg] = ringMeans(hbuf, sbuf, dbuf, abuf, hcount, m, holdTwist, holdCurv)
% The held connection of every tract (heldOmega) with the means over its
% ring of the transverse block of the connection (m = 2: the transverse
% component; sg is the trace), of the divergence term of MMF-4s and of the
% arc length of the ring's nodes (all zero before the first trusted node,
% so that such a tract coasts straight with sigma = 0).
Om = heldOmega(hbuf, hcount, m, holdTwist, holdCurv);
n  = size(hbuf, 1);
bl = zeros(n, m - 1, m - 1);  dv = zeros(n, 1);  sb = zeros(n, 1);
has = hcount > 0;
bl(has, :, :) = reshape(mean(sbuf(has, :, :, :), 2, 'omitnan'), nnz(has), m - 1, m - 1);
dv(has) = mean(dbuf(has, :), 2, 'omitnan');
sb(has) = mean(abuf(has, :), 2, 'omitnan');
bl(~isfinite(bl)) = 0;  dv(~isfinite(dv)) = 0;  sb(~isfinite(sb)) = 0;
sg = bl(:, 1);
if m == 3
    sg = bl(:, 1, 1) + bl(:, 2, 2);
end
end

function [hb, sb] = turnRing(hb, sb, En, Eo)
% The rings of tracts whose frames Eo were re-anchored to En [n x 3 x 3], in
% the coordinates of En: the curvature vectors hb(:,:,1,2:3) and the blocks
% sb [n x K x 2 x 2] turned by the rotation nearest to the projection between
% the two normal planes, as in transverseOf (empty slots stay NaN; the twist
% of a held connection is unchanged by a turn of the plane).
n = size(En, 1);
G = zeros(n, 2, 2);
for p = 1:2
    for q = 1:2
        G(:, p, q) = sum(En(:, p + 1, :) .* Eo(:, q + 1, :), 3);
    end
end
c = G(:, 1, 1) + G(:, 2, 2);
d = G(:, 1, 2) - G(:, 2, 1);
r = hypot(c, d);
c = c ./ r;  d = d ./ r;
a2 = hb(:, :, 1, 2);  a3 = hb(:, :, 1, 3);
k2 = c .* a2 + d .* a3;
k3 = -d .* a2 + c .* a3;
hb(:, :, 1, 2) = k2;  hb(:, :, 2, 1) = -k2;
hb(:, :, 1, 3) = k3;  hb(:, :, 3, 1) = -k3;
b11 = sb(:, :, 1, 1);  b12 = sb(:, :, 1, 2);  b21 = sb(:, :, 2, 1);  b22 = sb(:, :, 2, 2);
sb(:, :, 1, 1) = c .^ 2 .* b11 + c .* d .* (b12 + b21) + d .^ 2 .* b22;
sb(:, :, 1, 2) = c .^ 2 .* b12 + c .* d .* (b22 - b11) - d .^ 2 .* b21;
sb(:, :, 2, 1) = c .^ 2 .* b21 + c .* d .* (b22 - b11) - d .^ 2 .* b12;
sb(:, :, 2, 2) = d .^ 2 .* b11 - c .* d .* (b12 + b21) + c .^ 2 .* b22;
end

function [Om, sg, u] = marchedOmega(Om0, sg0, dv0, tau, uMin)
% MMF-4s: the connection and the transverse component marched over the arc
% length tau from the ring's centroid by the flatness law of the planar
% connection with the divergence term held, d sigma/ds = -sigma^2 + D, and
% the closure div(kappa e_1) = 0, d kappa/ds = -kappa sigma, i.e. with
% sigma = u'/u, u'' = D u, u(0) = 1,
% u'(0) = sigma_0: Omega = Omega_0/u (every component, so the ratio
% kappa/sigma stays constant for D = 0, where u = 1 + sigma_0 tau) and sigma
% = u'/u. The connection is floored at u = uMin (the caller stops the tract
% before the focus of a converging fan); a row without a trusted node
% (Omega_0 = 0, sigma_0 = 0) coasts straight. With three frame vectors
% sg0 is the transverse block [n x 2 x 2], see marchedOmega3.
if size(Om0, 2) == 3
    [Om, sg, u] = marchedOmega3(Om0, sg0, tau, uMin);
    return
end
[u, up] = marchLaw(sg0, dv0, tau);
sg = up ./ u;
sg(~isfinite(sg)) = 0;
Om = Om0 ./ max(u, uMin);
end

function [Om, sg, u] = marchedOmega3(Om0, B0, tau, uMin)
% MMF-4s with three frame vectors, the divergence term zero: dB/ds = -B^2
% and da/ds = -B' a for the transverse block B and the curvature vector
% a = (Omega_12, Omega_13), so U = I + tau B_0, B = B_0 U^-1 and a = U^-T a_0
% (the adjugate of U' over u = det U = 1 + tau tr B_0 + tau^2 det B_0, floored
% at uMin as in marchedOmega), and sigma = tr B = u'/u. The rest of the
% held connection is left as it is.
b11 = B0(:, 1, 1);  b12 = B0(:, 1, 2);  b21 = B0(:, 2, 1);  b22 = B0(:, 2, 2);
tr  = b11 + b22;
dt  = b11 .* b22 - b12 .* b21;
u   = 1 + tau .* tr + tau .^ 2 .* dt;
sg  = (tr + 2 * tau .* dt) ./ u;
sg(~isfinite(sg)) = 0;
uf  = max(u, uMin);
a2  = Om0(:, 1, 2);  a3 = Om0(:, 1, 3);
k2  = ((1 + tau .* b22) .* a2 - tau .* b21 .* a3) ./ uf;
k3  = ((1 + tau .* b11) .* a3 - tau .* b12 .* a2) ./ uf;
Om  = Om0;
Om(:, 1, 2) = k2;  Om(:, 2, 1) = -k2;
Om(:, 1, 3) = k3;  Om(:, 3, 1) = -k3;
end

function [u, up] = marchLaw(sg0, dv0, tau)
% u and u' of u'' = D u, u(0) = 1, u'(0) = sigma_0, at tau (columns):
% 1 + sigma_0 tau for D = 0, cosh/sinh for D > 0, cos/sin for D < 0.
u  = 1 + sg0 .* tau;
up = sg0 + 0 * tau;
pos = dv0 > 0;  neg = dv0 < 0;
if any(pos)
    a = sqrt(dv0(pos));  t = tau(pos);  s0 = sg0(pos);
    u(pos)  = cosh(a .* t) + s0 ./ a .* sinh(a .* t);
    up(pos) = a .* sinh(a .* t) + s0 .* cosh(a .* t);
end
if any(neg)
    a = sqrt(-dv0(neg));  t = tau(neg);  s0 = sg0(neg);
    u(neg)  = cos(a .* t) + s0 ./ a .* sin(a .* t);
    up(neg) = -a .* sin(a .* t) + s0 .* cos(a .* t);
end
end

function [sig, dv, bl] = transverseOf(X, E, evalW, evalMF, expdim, m, delta, wantDiv, evalCL, holdMin)
% The transverse component sigma = sum_{j>1} w_1j(e_j) = div e_1 of the
% data's connection at the rows of X along the direction of travel: the
% data's frame with its e_1 pointing the way the carried frame's does (the
% carried frame itself when there is no data frame), and, with wantDiv,
% the divergence term D = div(kappa e_2) = d kappa/d e_2 - kappa^2 of
% MMF-4s, kappa = w_12(e_1) the data's curvature, its derivative along e_2
% by central differences over delta (planar connection; NaN where a probe
% leaves the data or falls into the zone, c < holdMin, so that a node next
% to the zone contributes no divergence to the ring). bl is what the ring
% keeps of it: sig for m = 2, for m = 3 the transverse block B_pq =
% e_p . d e_1/d e_q, p, q = 2, 3, of the data's frame along the travel [n x
% 2 x 2], turned onto the carried normal plane by the rotation nearest to
% the projection between the two planes (the carried frame being the only
% one in which it means the same from node to node).
n  = size(X, 1);
wq = evalW(X(:, 1:expdim));                                   % [n x m x m x expdim]
if isempty(evalMF)
    Et = E;  s = ones(n, 1);
else
    Et = evalMF(X(:, 1:expdim));                              % [n x m x spacedim]
    s  = sign(sum(Et(:, 1, 1:expdim) .* E(:, 1, 1:expdim), 3));  s(s == 0) = 1;
end
sig = zeros(n, 1);
for j = 2:m
    for k = 1:expdim
        sig = sig + wq(:, 1, j, k) .* Et(:, j, k);
    end
end
sig = s .* sig;
bl  = sig;
if m == 3
    Et(:, 3, :) = s .* Et(:, 3, :);                           % with e_1 along the travel, right-handed
    bl = zeros(n, 2, 2);
    for p = 1:2
        for q = 1:2
            for k = 1:expdim
                bl(:, p, q) = bl(:, p, q) + wq(:, 1, p + 1, k) .* Et(:, q + 1, k);
            end
        end
    end
    bl(:, 1, :) = s .* bl(:, 1, :);                           % the data's block on its own normal plane
    G  = zeros(n, 2, 2);                                      % that plane turned onto the carried one
    for p = 1:2
        for q = 1:2
            G(:, p, q) = sum(E(:, p + 1, 1:expdim) .* Et(:, q + 1, 1:expdim), 3);
        end
    end
    c  = G(:, 1, 1) + G(:, 2, 2);
    d  = G(:, 1, 2) - G(:, 2, 1);
    r  = hypot(c, d);
    R  = zeros(n, 2, 2);
    R(:, 1, 1) = c ./ r;   R(:, 1, 2) = d ./ r;
    R(:, 2, 1) = -d ./ r;  R(:, 2, 2) = c ./ r;
    bl = pagemul(pagemul(R, bl), permute(R, [1 3 2]));
end
dv  = zeros(n, 1);
if wantDiv
    e1 = s .* reshape(Et(:, 1, 1:expdim), n, expdim);         % the data's frame along the travel
    e2 = s .* reshape(Et(:, 2, 1:expdim), n, expdim);
    Y  = X(:, 1:expdim);
    kp = dataCurvature(Y + delta * e2, e1, evalW, evalMF, expdim);
    km = dataCurvature(Y - delta * e2, e1, evalW, evalMF, expdim);
    k0 = dataCurvature(Y, e1, evalW, evalMF, expdim);
    dv = (kp - km) / (2 * delta) - k0 .^ 2;
    cp = evalCL(Y + delta * e2);  cm = evalCL(Y - delta * e2);
    dv((isfinite(cp) & cp < holdMin) | (isfinite(cm) & cm < holdMin)) = NaN;
end
end

function kap = dataCurvature(Y, e1ref, evalW, evalMF, expdim)
% The data's curvature kappa = w_12(e_1) at the rows of Y, for the data's
% e_1 pointing the way e1ref does.
n  = size(Y, 1);
wq = evalW(Y);
Et = evalMF(Y);
e1 = reshape(Et(:, 1, 1:expdim), n, expdim);
s  = sign(sum(e1 .* e1ref, 2));  s(s == 0) = 1;
kap = zeros(n, 1);
for k = 1:expdim
    kap = kap + wq(:, 1, 2, k) .* e1(:, k);
end
kap = s .* kap;
end

function [Om, bad, th] = finiteOmega(Om)
% Rotation rate th = sqrt(-tr(Om^2)/2) of the skew matrices Om [n x m x m];
% rows with a non-finite Om are flagged in bad and replaced by zero.
[n, m, ~] = size(Om);
bad = any(any(~isfinite(Om), 2), 3);
Om(bad, :, :) = 0;
th2 = zeros(n, 1);
for i = 1:m-1
    for j = i+1:m
        th2 = th2 + Om(:, i, j) .^ 2;
    end
end
th = sqrt(th2);
end

% =========================================================================
function [g, ok] = guideAt(guide, X, e1, tol)
% 'Guide': the direction to follow at the rows of X for the headings e1
% [n x spacedim], at unit length and pointing the way e1 does; ok where it is
% finite and within tol of e1 (modulo sign, so at most pi/2).
g   = double(guide(X, e1));
g   = g ./ sqrt(sum(g .^ 2, 2));
al  = sum(g .* e1, 2);
s   = sign(al);  s(s == 0) = 1;
g   = s .* g;  al = s .* al;
r   = e1 - al .* g;                                 % the part of e_1 normal to the guide
ang = atan2(sqrt(sum(r .^ 2, 2)), al);
ok  = all(isfinite(g), 2) & all(isfinite(e1), 2) & ang <= tol;
end

function [Om, ok] = guideOmega(X, E, h, guide, tol, expdim, m)
% 'Guide': the connection of a step that starts at a guided node, in the
% carried frame E [n x m x spacedim] at X [n x spacedim]: the constant
% curvature that turns e_1, over the arc h, onto the guide at the end of the
% straight step X + h e_1, in the plane of the two (Omega_1j = e_j . kappa,
% |kappa| = angle/h). ok marks the rows where the guide has a direction within
% tol there; the other rows of Om are zero and their step is left to the coast.
n  = size(X, 1);
sd = size(E, 3);
e1 = reshape(E(:, 1, :), n, sd);
Xp = X + h * e1;
[g, ok] = guideAt(guide, Xp(:, 1:expdim), e1, tol);
Om = zeros(n, m, m);
if any(ok)
    rows = find(ok);
    al = sum(g(rows, :) .* e1(rows, :), 2);
    kv = g(rows, :) - al .* e1(rows, :);            % the part of the guide normal to the heading
    nk = sqrt(sum(kv .^ 2, 2));
    sc = zeros(size(nk));
    nz = nk > 0;
    sc(nz, 1) = atan2(nk(nz, 1), al(nz, 1)) ./ (h * nk(nz, 1));   % the turn over the step, per unit of arc
    kv = sc .* kv;                                  % the curvature vector
    for j = 2:m
        w = sum(reshape(E(rows, j, :), numel(rows), sd) .* kv, 2);
        Om(rows, 1, j) = w;
        Om(rows, j, 1) = -w;
    end
end
end

function F = turnOnto(F, b)
% 'Guide': the frame F [1 x m x spacedim] with its e_1 turned onto the
% direction b by the smallest rotation (turnFrame), and orthonormal to
% rounding however often it is applied: e_1 is set to b and the others are
% orthogonalized on it. turnFrame alone multiplies the rounding of |e_1| at
% every application: after some twenty nodes the frame was no longer
% orthonormal.
a = reshape(F(1, 1, :), 1, []);
a = a / norm(a);
b = b / norm(b);
F = turnFrame(F, a, b);
F(1, 1, :) = b;
F = orthonormalize(F);
end

function Om = putRows(Om, rows, OmR)
% Om [n x m x m] with the rows flagged in rows replaced by OmR.
Om(rows, :, :) = OmR;
end

function F = turnFrame(F, a, b)
% The frame F [1 x m x spacedim] turned by the smallest rotation that takes
% the unit vector a to the unit vector b (rows; a ~= -b): the reflection
% across the plane normal to a followed by the one across the plane normal to
% a + b, a rotation by the angle between a and b in their plane, whatever
% the dimension. With e_1 = a the turned frame has e_1 = b and stays
% orthonormal.
c = a + b;
d = 1 + a * b.';
for j = 1:size(F, 2)
    v = reshape(F(1, j, :), 1, []);
    w = v - 2 * (v * a.') * a;
    F(1, j, :) = w - ((w * c.') / d) * c;
end
end

% =========================================================================
function [Xn, En] = poseExp(X, E, Om, cvel, h)
% Exponential of the pose with the constant angular velocity Om (skew,
% [n x m x m]) and the velocity cvel*e_1 over the arc length h:
%     En = exp(h Om) E,    Xn = X + cvel * sum_j [int_0^h exp(s Om) ds]_1j e_j,
% with exp(h Om) = I + A Om + B Om^2 and int_0^h exp(s Om) ds = h I + B Om
% + D Om^2 (Rodrigues; theta^2 = -tr(Om^2)/2 is the squared rotation rate).
[n, m, ~] = size(E);
th2 = zeros(n, 1);
for i = 1:m-1
    for j = i+1:m
        th2 = th2 + Om(:, i, j) .^ 2;
    end
end
th = sqrt(th2);
a  = h * th;
A  = zeros(n, 1);  B = zeros(n, 1);  D = zeros(n, 1);
big = a > 1e-3;
A(big) = sin(a(big)) ./ th(big);
B(big) = (1 - cos(a(big))) ./ th2(big);
D(big) = (a(big) - sin(a(big))) ./ (th2(big) .* th(big));
sm = ~big;
a2 = a(sm) .^ 2;
A(sm) = h   * (1   - a2/6   + a2.^2/120);
B(sm) = h^2 * (1/2 - a2/24  + a2.^2/720);
D(sm) = h^3 * (1/6 - a2/120 + a2.^2/5040);

Om2 = zeros(n, m, m);
for i = 1:m
    for j = 1:m
        for l = 1:m
            Om2(:, i, j) = Om2(:, i, j) + Om(:, i, l) .* Om(:, l, j);
        end
    end
end
R = A .* Om + B .* Om2;
for i = 1:m
    R(:, i, i) = R(:, i, i) + 1;
end
V1 = B .* Om(:, 1, :) + D .* Om2(:, 1, :);      % first row of the integral, [n x 1 x m]
V1(:, 1, 1) = V1(:, 1, 1) + h;

En = zeros(size(E));
Xn = X;
for j = 1:m
    Ej = E(:, j, :);                            % [n x 1 x spacedim]
    for i = 1:m
        En(:, i, :) = En(:, i, :) + R(:, i, j) .* Ej;
    end
    Xn = Xn + cvel * V1(:, 1, j) .* reshape(Ej, n, []);
end
end

% =========================================================================
function Om = connectionMatrix(X, E, evalW, evalMF, useGauge, expdim, m, dropTwist)
% Omega_ij = w_ij(e_1) at the positions X for the frames E, expressed in
% the coordinates of E: Omega = G Omegat G' with G = E Et' the rotation
% from the data frame Et(x) to E, and Omegat = sum_k wij_k(x) e_1k.
n  = size(X, 1);
wq = evalW(X(:, 1:expdim));                     % [n x m x m x expdim]
if size(wq, 2) ~= m || size(wq, 3) ~= m
    error('advanceFrame:badConnection', 'The connection has %d frames but the frames array %d.', size(wq, 2), m);
end
t  = reshape(E(:, 1, 1:expdim), n, expdim);     % direction of travel
Om = zeros(n, m, m);
for k = 1:expdim
    Om = Om + wq(:, :, :, k) .* t(:, k);
end
if useGauge
    Et = evalMF(X(:, 1:expdim));                % [n x m x spacedim]
    G  = zeros(n, m, m);
    for i = 1:m
        for j = 1:m
            G(:, i, j) = sum(E(:, i, :) .* Et(:, j, :), 3);
        end
    end
    Om = pagemul(pagemul(G, Om), permute(G, [1 3 2]));
end
Om = (Om - permute(Om, [1 3 2])) / 2;           % exactly skew (removes the differentiation error)
if dropTwist
    Om(:, 2, 3) = 0;
    Om(:, 3, 2) = 0;
end
end

function C = pagemul(A, B)
% Page-wise product C(:,i,j) = sum_l A(:,i,l) B(:,l,j) for [n x m x m] arrays.
[n, m, ~] = size(A);
C = zeros(n, m, m);
for i = 1:m
    for j = 1:m
        for l = 1:m
            C(:, i, j) = C(:, i, j) + A(:, i, l) .* B(:, l, j);
        end
    end
end
end

% =========================================================================
function E = orthonormalize(E)
% Gram-Schmidt of the frames E [n x m x spacedim] keeping the direction of
% e_1; for three frames in 3-D, e_3 = e_1 x e_2 (right-handed).
[n, m, d] = size(E);
nonfinite_in = any(any(~isfinite(E), 3), 2);
e1 = reshape(E(:, 1, :), n, d);
e1 = e1 ./ sqrt(sum(e1 .^ 2, 2));
e2 = reshape(E(:, 2, :), n, d);
e2 = e2 - sum(e2 .* e1, 2) .* e1;
e2 = e2 ./ sqrt(sum(e2 .^ 2, 2));
E(:, 1, :) = reshape(e1, n, 1, d);
E(:, 2, :) = reshape(e2, n, 1, d);
if m == 3
    if d == 3
        e3 = cross(e1, e2, 2);
    else
        e3 = reshape(E(:, 3, :), n, d);
        e3 = e3 - sum(e3 .* e1, 2) .* e1 - sum(e3 .* e2, 2) .* e2;
        e3 = e3 ./ sqrt(sum(e3 .^ 2, 2));
    end
    E(:, 3, :) = reshape(e3, n, 1, d);
end
% A frame that was not finite on input (a data frame outside the data, e.g.
% beyond a mask) is returned as NaN: the connection there is not finite
% either, and the march stops before the step. A finite frame that cannot be
% orthonormalized (zero or parallel vectors) is an error.
bad = any(any(~isfinite(E), 3), 2);
if any(bad & ~nonfinite_in)
    error('advanceFrame:degenerateFrame', 'A frame could not be orthonormalized (zero or parallel vectors).');
end
E(bad, :, :) = NaN;
end

% =========================================================================
function ang = headingAngle(A, B)
% Angle between the first vectors of the frames A and B, row by row, modulo
% sign (the data's e_1 is a line): accurate for small angles, at most pi/2,
% NaN where a frame is not finite.
g   = sum(A(:, 1, :) .* B(:, 1, :), 3);
r   = A(:, 1, :) - g .* B(:, 1, :);                 % part of e_1 normal to the other
ang = atan2(sqrt(sum(r .^ 2, 3)), abs(g));
end

function E = reanchorRows(E, Et, sel)
% Re-anchoring: the rows sel of E are replaced by the data frames Et with
% the sign of each vector chosen by the transported frame (an even number
% of flips, so right-handed).
if ~any(sel)
    return
end
[n, m, ~] = size(E);
g = zeros(n, m);
for i = 1:m
    g(:, i) = sum(E(:, i, :) .* Et(:, i, :), 3);
end
s = sign(g);
s(s == 0) = 1;
if m == 3
    odd = prod(s, 2) < 0;                        % make det = +1: flip the least aligned normal vector
    if any(odd)
        [~, imin] = min(abs(g(odd, 2:3)), [], 2);
        rows = find(odd);
        for q = 1:numel(rows)
            s(rows(q), imin(q) + 1) = -s(rows(q), imin(q) + 1);
        end
    end
end
for i = 1:m
    E(sel, i, :) = s(sel, i) .* Et(sel, i, :);
end
end

% =========================================================================
function [kappa, tau, theta] = curvatureTwist(Om, m)
% Curvature |kappa| = sqrt(w_12(e_1)^2 + w_13(e_1)^2), twist tau = w_23(e_1)
% and rotation rate theta = sqrt(kappa^2 + tau^2) of the frame.
if m == 3
    kappa = sqrt(Om(:, 1, 2) .^ 2 + Om(:, 1, 3) .^ 2);
    tau   = Om(:, 2, 3);
else
    kappa = abs(Om(:, 1, 2));
    tau   = zeros(size(kappa));
end
theta = sqrt(kappa .^ 2 + tau .^ 2);
end

% =========================================================================
function xb = clipToBoundary(xa, xn, lims, expdim)
% Point where the chord xa -> xn (xa inside, xn outside) crosses the boundary.
t = 1;
for c = 1:expdim
    for e = 1:2
        dx = xn(c) - xa(c);
        if dx ~= 0
            tc = (lims(c, e) - xa(c)) / dx;
            if tc >= 0 && tc < t
                t = tc;
            end
        end
    end
end
xb = xa + t * (xn - xa);
end
