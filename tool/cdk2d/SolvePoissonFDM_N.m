function Uval = SolvePoissonFDM_N(xf, yf, F_val)

   % Plotting and formatting definitions
    lw='linewidth'; fs='fontsize'; format compact;

    % The 1D grids xf and yf define the discretization directly.
    % They are the GLL nodes scaled to the physical domain, so the
    % polynomial order and the domain lengths are inferred from them.
    % (xf and yf are assumed to hold the same number of points.)
    xf = xf(:); yf = yf(:);
    N = length(xf) - 1; N1 = N+1;
    L1 = xf(end) - xf(1);   % domain length along the local x1 axis
    L2 = yf(end) - yf(1);   % domain length along the local x2 axis

    % 1D Reference Operators: Bh = diag(w), Dh = deriv_mat(z)
    [Ah, Bh, Ch, Dh, zh, wh] = semhat(N); Ih = speye(N1);

    % Restriction matrices (homogeneous Neumann)
    % Neumann boundaries impose no constraint on the solution values, so
    % all N+1 nodes (boundary included) remain active degrees of freedom.
    Rx = Ih(1:end, :); nx = size(Rx, 1);
    Ry = Ih(1:end, :); ny = size(Ry, 1);

    Ix = speye(nx); Iy = speye(ny);

    % Scale 1D operators to the local lengths L1 and L2
    L1_half = L1/2; L1_inv = 1./L1_half;
    L2_half = L2/2; L2_inv = 1./L2_half;

    A1_ref = L1_inv * Ah;
    B1_ref = L1_half * Bh;
    A1 = Rx * A1_ref * Rx';
    B1 = Rx * B1_ref * Rx';

    A2_ref = L2_inv * Ah;
    B2_ref = L2_half * Bh;
    A2 = Ry * A2_ref * Ry';
    B2 = Ry * B2_ref * Ry';

    % Use the supplied 1D grids along x1 and x2 (all nodes for Neumann)
    x1_1d = xf;
    x2_1d = yf;

    % Full (boundary-inclusive) node set for the solve
    x1_int = Rx * x1_1d;
    x2_int = Ry * x2_1d;
    [X1, X2] = ndgrid(x1_int, x2_int);

    % --- Coordinate Transformation ---
    % theta defines the orientation of the principal diffusion axes
    % in physical (X, Y) space
    % X_phys = X1 * cos(theta) - X2 * sin(theta);
    % Y_phys = X1 * sin(theta) + X2 * cos(theta);

    % --- Fast Diagonalization Method Solve ---
    % Anisotropic stiffness: k1*(A1 x B2) + k2*(B1 x A2)
    [S1, D1] = gen_eig_ortho(A1, B1);
    [S2, D2] = gen_eig_ortho(A2, B2);

    % Eigenvalues combine with anisotropic coefficients
    Di = kron(Iy, D1) + kron(D2, Ix);

    % Pure Neumann is singular: the constant mode (smallest eigenvalue) sits
    % at index (1,1) since gen_eig_ortho sorts eigenvalues ascending. Pin it
    % to avoid dividing by zero, then project it out of the solution.
    eig0 = Di(1,1);
    if abs(eig0) < 1000*eps
        Di(1,1) = 1;
    end

    Di = 1 ./ diag(Di);

    if abs(eig0) < 1000*eps
        Di(1) = 0;
    end

    Di = reshape(Di, nx, ny);

    % Project the source term to the RHS
    Fint = B2 * F_val * B1';

    % Spectral modal solve
    Fhat = S2' * Fint * S1;
    Uhat = Di .* Fhat;
    Uval    = S2 * Uhat * S1';

    % % --- Visualization ---
    % figure(1);
    % surf(X_phys, Y_phys, Uval);
    % title(['Anisotropic Solution (\theta = ', num2str(theta*(180/pi)), ...
    %        '^\circ, k_1 = ', num2str(k1), ', k_2 = ', num2str(k2), ')'], fs, 16);
    % xlabel('Physical X', fs, 14); ylabel('Physical Y', fs, 14); zlabel('U', fs, 14);
    % axis tight;
    % drawnow;

end
