function [u_vals, E_vals, m_vals, diag1nostics] = arclength_FCH_func_2D(u0, m0, eps, eta, Grid, opts)
% ARCLENGTH_FCH_FUNC  Pseudo-arclength continuation of FCH steady states.
%
% [u_vals, E_vals, m_vals, diag1nostics] = arclength_FCH_func_2D(u0, m0, eps, eta, Grid)
% [...] = arclength_FCH_func_2D(u0, m0, eps, eta, Grid, opts)
%
% Uses a cosine-only (even-symmetric) representation: u is assumed even
% about the domain center, so its Fourier coefficients ck are real and
% palindromic (ck(N+2-j) = ck(j)). The state is stored as the reduced,
% real vector c = ck(1:N/2+1) of independent cosine amplitudes rather than
% the full complex ck. This eliminates the translation mode by
% construction -- du/dx is odd, so translation simply isn't a direction
% available within the even/cosine subspace -- instead of relying on
% bordering to paper over it after the fact.
%
% Inputs:
%   u0 - initial profile (physical space, column vector of length N),
%        typically the SAV time-stepper's output (e.g. Results.uu{end}).
%        u0 does not need to already be a converged steady state: it is
%        pre-relaxed here with a semi-implicit gradient descent before
%        continuation starts (see gradient_descent_cos below), since ANY
%        spatially constant profile is an *exact* root of compute_mu, and
%        starting the corrector too far from the true non-trivial branch
%        can converge it onto that trivial constant branch instead.
%   m0 - initial mass (target mean value). The branch is continued in
%        both increasing and decreasing m from this starting point.
%   eps, eta - FCH parameters (eta1 = eta2 = eta).
%   Grid - from SSAV_FCH_helpers.generate_Grid, same size as u0; the grid
%        must have the same number of points in each direction.
%   opts - optional struct; any field left out takes its default:
%       ds_max           largest arclength step, as an RMS change of the
%                        profile (0.01). Larger steps can cut across folds
%                        and branch points onto other branches.
%       max_steps        steps per direction (5000)
%       stability_every  check linear stability at every k-th point (1).
%                        The check needs the dense Jacobian (and eig);
%                        0 skips it, so the dense Jacobian is built only
%                        when the GMRES preconditioner needs refreshing.
%                        Points without a check get stability 0.
%
% Linear solves in the corrector and for the tangent use right-
% preconditioned GMRES with the matrix-free Jacobian. The preconditioner
% is the LU factorization of the bordered matrix at an earlier point (see
% build_preconditioner); it is rebuilt only when GMRES stops converging
% quickly, or whenever the dense Jacobian is available anyway.
%
% Outputs:
%   u_vals - 1xK cell array of profiles along the combined branch, both
%            directions spliced together into one continuous sequence
%            (ordered from the decreasing-m end through to the
%            increasing-m end).
%   E_vals - 1xK vector of energies, aligned with u_vals.
%   m_vals - 1xK vector of masses, aligned with u_vals.
%   diag1nostics - struct with fields:
%       gd_resid        residual history from the initial gradient descent
%       polish_resid    residual history from the fixed-mass Newton polish
%                       that follows gradient descent (see
%                       newton_polish_cos below)
%       t0              initial tangent vector used (increasing-m sign)
%       stability       1xK vector aligned with m_vals/E_vals: +1 where
%                       linearly stable under u_t = mu (every eigenvalue
%                       of the Jacobian, restricted to the
%                       mass-conserving subspace, has negative real
%                       part), -1 otherwise, 0 where not checked (see
%                       opts.stability_every). Only the sign is kept, not
%                       the full spectrum (see extend_branch below).
%       inc, dec        per-direction diag1nostic structs from
%                       extend_branch (stop_reason, steps, final_ds,
%                       gmres_its, prec_builds)

% eps = 0.1;      eta = eps^2;

tic;

% generate grid
% dim = 2;
% Lx = 2*pi;      Ly = 2*pi;
% L = [Lx, Ly];
% 
% Nx = size(u0, 2);       Ny = size(u0, 1);
% % N = [Nx, Ny];
% 
% Grid = SSAV_FCH_helpers.generate_Grid(L, [Nx, Ny], dim);
N = prod(Grid.N);

Ncx = Grid.N(1)/2 + 1;
Ncy = Grid.N(2)/2 + 1;

Grid.Nc = [Ncx, Ncy];       % number of independent cosine (even) Fourier coefficients

if nargin < 6, opts = struct(); end

% Weights of the arclength inner product on the reduced coefficients.
% Each reduced coefficient c(i,j) stands for 1, 2 or 4 entries of the full
% ck (interior indices are mirrored in each direction), so by Parseval
%   sum(Grid.wc .* c.^2) = mean((u - mean(u)).^2)
% with the mean mode c(1) given weight 0: it equals m, which the arclength
% norm counts separately. One unit of arclength is then an RMS change of 1
% in the profile (or a change of 1 in m), independent of the grid size.
% (The previous (1/Nc)*c'*c weighting made the profile part ~Nc times too
% light, so the arclength constraint was in effect "dm = ds" and did not
% limit how far the profile could move in one step.)
w1 = [1; 2*ones(Ncx - 2, 1); 1];
w2 = [1; 2*ones(Ncy - 2, 1); 1];
Grid.wc = reshape(w1 * w2', [], 1);
Grid.wc(1) = 0;

ck = fftn(u0) / prod(N);
c = reduce_cos(ck, Grid.N, Grid.Nc);      % restrict to the cosine (even) subspace

% The SAV time-stepper's output may not be relaxed all the way to a
% genuine non-trivial steady state. That matters here more than it might
% seem: ANY spatially constant profile is an *exact* root of compute_mu,
% for every value of the mean -- so if the corrector starts too far from
% the true non-trivial branch, Newton's iteration can converge onto that
% trivial constant branch instead (this is the "energy locked at -eta/4"
% failure mode). Pre-relax with a robust (if slower) gradient descent
% before handing the profile to Newton.
gd_maxit = 5000;
gd_tol = 1e-3;
[c, gd_resid] = gradient_descent_cos(c, eps, eta, Grid, gd_maxit, gd_tol);

% Gradient descent is robust far from a solution but can plateau well
% short of full convergence -- a genuine limitation of this simple
% first-order scheme, not a step-count or step-size-floor issue (more
% iterations or a much smaller minimum step size don't move the plateau
% at all). Follow up with a plain, fixed-mass Newton polish: it converges
% much faster once reasonably close, which is exactly the regime
% gradient descent's plateau should leave us in.
polish_maxit = 100;
polish_tol = 1e-8;
[c, polish_resid] = newton_polish_cos(c, m0, eps, eta, Grid, polish_maxit, polish_tol);

ck = expand_cos(c, Grid.N, Grid.Nc);
u = real(ifftn(ck * N));
m = m0;

E = SSAV_FCH_helpers.compute_E_direct(u, ck*N, eps, eta, Grid);       %#ok<NASGU> initial E(u), unused after this (extend_branch recomputes it)


% Relaxation-only mode: return without continuation.
if isfield(opts, 'relax_only') && opts.relax_only

    u_vals = {u};
    E_vals = E;
    m_vals = m0;
    mu = compute_mu_cos(c,eps,eta,Grid);

    diag1nostics = struct( ...
        'gd_resid', gd_resid, ...
        'polish_resid', polish_resid, ...
        'final_residual', norm(mu(2:end)));

    return
end

% ------------------------------------------------------------------------
% Initial tangent. A "correct" null-vector from the SVD of the bordered
% Jacobian is only well-defined when there's a single, clearly-isolated
% smallest singular value; near clustered near-degenerate points (several
% modes hovering close to marginal at once) which direction gets picked is
% numerically fragile, and can carry a built-in bias toward jumping onto
% the wrong branch on the very first predictor step. A random tangent
% avoids that particular bias, but being random it can occasionally point
% toward the wrong nearby branch anyway -- initialize_t instead computes a
% deterministic tangent from the actual Jacobian at the actual current
% profile (see its comments), which has neither problem.
t0 = initialize_t(u, c, eps, eta, Grid);

% ------------------------------------------------------------------------
% Extend the branch in both directions from the same relaxed starting
% point, then splice the two histories into one continuous array.

if nargin < 6, opts = struct(); end
ds_start = 1E-6;
ds_max = get_opt(opts, 'ds_max', 0.01);         % in the weighted norm above: RMS profile change per step
max_steps = get_opt(opts, 'max_steps', 5000);
stab_every = get_opt(opts, 'stability_every', 1);
loop_tol = ds_max;          % closed-loop detection threshold (weighted norm): within one step of the start

% Two-sided bound: folds can send either direction's branch past either
% boundary (an "increasing m" branch can fold over and start decreasing,
% and vice versa), so both directions use the same absolute [0, 1] bound
% rather than a single direction-specific target.
m_bounds = [0, 1];

fprintf('=== extending in increasing m ===\n');
[data_inc, uvals_inc, stab_inc, diag1_inc] = extend_branch(c, m, u, t0, eps, eta, Grid, ...
    ds_start, ds_max, max_steps, m_bounds, loop_tol, stab_every);

fprintf('=== extending in decreasing m ===\n');
[data_dec, uvals_dec, stab_dec, diag1_dec] = extend_branch(c, m, u, -t0, eps, eta, Grid, ...
    ds_start, ds_max, max_steps, m_bounds, loop_tol, stab_every);

% Splice: reversed decreasing branch (from its far end back to the shared
% starting point) followed by the increasing branch forward from the
% start (the starting point itself is dropped from the second half since
% it's already the last column of the first half).
data = [fliplr(data_dec), data_inc(:, 2:end)];
u_vals = [fliplr(uvals_dec), uvals_inc(2:end)];
stability = [fliplr(stab_dec), stab_inc(2:end)];

m_vals = data(1, :);
E_vals = data(2, :);

diag1nostics = struct( ...
    'gd_resid', gd_resid, ...
    'polish_resid', polish_resid, ...
    't0', t0, ...
    'stability', stability, ...
    'inc', diag1_inc, ...
    'dec', diag1_dec);

elapsedTime = toc;
disp(['Continuation run time:', num2str(elapsedTime), ' seconds.']);

end



function Hv = fch_jac(u, v, eps, eta, Grid)
% Action of Jacobian on one vector

N = prod(Grid.N);

[~, dF, d2F] = SSAV_FCH_helpers.compute_F(u, 0);
d3F = 6*u;

what = -eps^2*Grid.k2.*fftn(u)/N - fftn(dF)/N;
w = real(ifftn(what*N));

dv = real(ifftn(N * v));

dwhat = -eps^2*Grid.k2.*v - fftn(d2F.*dv)/N;
dw = real(ifftn(N * dwhat));

Hv = -eps^2*Grid.k2.*dwhat ...
     - fftn(d2F.*dw)/N ...
     - fftn(d3F.*dv.*w)/N ...
     + eta*dwhat;
Hv = -Grid.k2.*Hv;

end

% Build the full Jacobian
function J = fch_jac_matrix(u, ck, eps, eta, Grid)
%FCH_JAC_MATRIX  Dense FCH Hessian/Jacobian matrix assembled by matvecs.
%   Intended for small 1D or small 2D problems.

J = zeros(Grid.N);

e = zeros(size(u));

for i = 1:Grid.N
    e(i) = 1;
    col = fch_jac(u, e, eps, eta, Grid);
    J(:,i) = col(:);
    e(i) = 0;

end
end
%------------------

function mu = compute_mu(ck, eps, eta, Grid)
N = prod(Grid.N);
u = real(ifftn(N*ck));
[~, dF, d2F] = SSAV_FCH_helpers.compute_F(u, 0);

what = -eps^2.*Grid.k2.*ck - fftn(dF)/N;
w = real(ifftn(what*N));
mu = -eps^2*Grid.k2.*what - fftn(d2F.*w)/N + eta*what;
mu = -Grid.k2.*mu;
end

function t = initialize_t(u, c, eps, eta, Grid)
% Deterministic initial tangent via implicit differentiation of the
% constrained system at the CURRENT profile (u, c) -- not a random
% direction, and not a finite difference of the idealized analytic
% tanh-front formula (which only reflects the simplest possible branch,
% not whichever branch (u, c) actually sits on).
%
% The mass parameter m enters only through the constraint c(1) = m, never
% through compute_mu directly, so differentiating the whole constrained
% system -- c(1) = m, compute_mu_cos(c) = 0 on rows 2:end -- with respect
% to m gives:
%   J(2:end,:) * dc/dm = 0      (interior/physics rows)
%   dc(1)/dm = 1                (from differentiating c(1) = m)
% This is a well-posed (Nc x Nc) linear system for dc/dm at a regular
% (non-fold) point; solve it directly, then set dm/ds = 1 as the
% reference direction before normalizing. Being deterministic, this has
% no risk of an unlucky draw pointing toward the wrong nearby branch, the
% way a random initial tangent occasionally can.

Nc = prod(Grid.Nc);
J = fch_jac_matrix_cos(u, c, eps, eta, Grid);

e1_row = zeros(1, Nc);   e1_row(1) = 1;
A0 = [J(2:end,:); e1_row];
rhs = [zeros(Nc-1, 1); 1];

dc_dm = A0 \ rhs;

t = [dc_dm; 1];
t = t / sqrt(sum(Grid.wc .* t(1:end-1).^2) + t(end)^2);     % same norm as extend_branch

end

%------------------------------------------------------------------------
% cosine (even-symmetric) reduction: since the AC/FCH equations have no
% explicit x-dependence and only involve even-order derivatives and even
% nonlinearities, they are equivariant under x -> -x, i.e. they map the
% subspace of even u (real, palindromic ck) to itself. That lets us work
% entirely with the reduced, real vector of independent cosine amplitudes
% c = ck(1:N/2+1), instead of the full redundant complex ck.

function ck_full = expand_cos(c, N, Nc)
% Build the full length-N ck from the reduced cosine coefficients c
% (length N/2+1). Grid.x is centered at x=0 but is a 1-indexed grid
% x_i = i*dx - L/2, so the true reflection point sits half a period off
% from the standard (0-indexed) FFT phase origin. That means an even u
% does NOT simply give a real, palindromic ck here -- ck picks up a known
% linear phase exp(-2*pi*i*k*(N/2-1)/N). We build the real/palindromic
% ("de-rotated") array first, then undo that phase to get the actual ck.

c = reshape(c, Nc(1), Nc(2));

ck_derot = zeros(N(1), N(2));
ck_derot(1:Nc(1), 1:Nc(2)) = c;

ck_derot(Nc(1)+1:N(1), 1:Nc(2)) = c(Nc(1)-1:-1:2, :);
ck_derot(:, Nc(2)+1:N(2)) = ck_derot(:, Nc(2)-1:-1:2);

kx = (0:N(1)-1);
ky = (0:N(2)-1)';

phase_x = exp(2i*pi*kx*(N(1)/2-1)/N(1));
phase_y = exp(2i*pi*ky*(N(2)/2-1)/N(2));

phase = phase_y * phase_x;

ck_full = ck_derot .* conj(phase);
end

function c = reduce_cos(ck_full, N, Nc)
% Restrict a full length-N ck (assumed to come from an even u) down to the
% reduced cosine coefficients c (length N/2+1). First undoes the grid's
% phase offset (see expand_cos) so the result is real & palindromic, then
% averages the two mirrorexd entries for robustness (e.g. against roundoff).
kx = (0:N(1)-1);
ky = (0:N(2)-1)';

phase_x = exp(2i*pi*kx*(N(1)/2-1)/N(1));
phase_y = exp(2i*pi*ky*(N(2)/2-1)/N(2));

phase = phase_y * phase_x;

D = ck_full .* phase;

A = D(1:Nc(1), 1:Nc(2));

% Reflection indices.
ix = 1:Nc(1);
iy = 1:Nc(2);

ix(2:Nc(1)-1) = N(1) - (2:Nc(1)-1) + 2;
iy(2:Nc(2)-1) = N(2) - (2:Nc(2)-1) + 2;

% Average reflected x coefficients.
if Nc(1) > 2
    idx = 2:Nc(1)-1;
    A(idx,:) = 0.5*(A(idx,:) + D(ix(idx),1:Nc(2)));
end

% Average reflected y coefficients.
if Nc(2) > 2
    idx = 2:Nc(2)-1;
    A(:,idx) = 0.5*(A(:,idx) + D(1:Nc(1),iy(idx)));
end

c = real(A(:));

% ck_derot = ck_full .* phase;
% 
% c = real(ck_derot(1:Nc(1), 1:Nc(2)));
% 
% for i = 1:Nc(1)
%     for j = 1:Nc(2)
% 
%         ix = N(1) - i + 2;
%         iy = N(2) - j + 2;
% 
%         if i > 1 && i < Nc(1)
%             c(i,j) = real(0.5*(ck_derot(i,j) + ck_derot(ix,j)));
%         end
% 
%         if j > 1 && j < Nc(2)
%             c(i,j) = real(0.5*(c(i,j) + ck_derot(i,iy)));
%         end
% 
%     end
% end
% 
% c = c(:);

end

function C = reduce_cos_batch(CK, N, Nc)
% Vectorized reduction for a batch of Fourier coefficient arrays.

% B = size(CK,3);

kx = 0:N(1)-1;
ky = (0:N(2)-1)';

phase_x = exp(2i*pi*kx*(N(1)/2-1)/N(1));
phase_y = exp(2i*pi*ky*(N(2)/2-1)/N(2));

phase = reshape(phase_y*phase_x,N(1),N(2),1);

D = CK .* phase;

A = D(1:Nc(1),1:Nc(2),:);

ix = 1:Nc(1);
iy = 1:Nc(2);

if Nc(1)>2
    ix(2:Nc(1)-1) = N(1)-(2:Nc(1)-1)+2;
    idx = 2:Nc(1)-1;

    A(idx,:,:) = 0.5*(A(idx,:,:) + D(ix(idx),1:Nc(2),:));
end

if Nc(2)>2
    iy(2:Nc(2)-1) = N(2)-(2:Nc(2)-1)+2;
    idx = 2:Nc(2)-1;

    A(:,idx,:) = 0.5*(A(:,idx,:) + D(1:Nc(1),iy(idx),:));
end

C = reshape(real(A),Nc(1)*Nc(2),[]);

end



function mu_c = compute_mu_cos(c, eps, eta, Grid)
ck_full = expand_cos(c, Grid.N, Grid.Nc);
mu_full = compute_mu(ck_full, eps, eta, Grid);
mu_c = reduce_cos(mu_full, Grid.N, Grid.Nc);
end

function Hv = fch_jac_cos(u, vc, eps, eta, Grid)
v_full = expand_cos(vc, Grid.N, Grid.Nc);
Hv_full = fch_jac(u, v_full, eps, eta, Grid);
Hv = reduce_cos(Hv_full, Grid.N, Grid.Nc);
end

function J = fch_jac_matrix_cos(u, c, eps, eta, Grid)
% Dense (N/2+1)x(N/2+1) real Jacobian in the reduced cosine basis.

Nc = prod(Grid.Nc);
J = zeros(Nc, Nc);

% e = zeros(Nc, 1);

batch_size = 32;

for first = 1:batch_size:Nc

    last = min(first+batch_size-1,Nc);
    idx = first:last;

    V = zeros(Nc,numel(idx));
    V(sub2ind(size(V),idx,1:numel(idx))) = 1;

    J(:,idx) = fch_jac_cos_batch(u,V,eps,eta,Grid);

end

% for i = 1:Nc
%     e(i) = 1;
%     col = fch_jac_cos(u, e, eps, eta, Grid);
%     J(:,i) = col(:);
%     e(i) = 0;
% end
end

function J = fch_jac_matrix_cos_old(u, c, eps, eta, Grid)
% Dense (N/2+1)x(N/2+1) real Jacobian in the reduced cosine basis.

Nc = prod(Grid.Nc);
J = zeros(Nc, Nc);

e = zeros(Nc, 1);


for i = 1:Nc
    e(i) = 1;
    col = fch_jac_cos(u, e, eps, eta, Grid);
    J(:,i) = col(:);
    e(i) = 0;
end

end

function CK = expand_cos_batch(C, N, Nc)
% C: Nc(1)*Nc(2) x batch_size
% CK: N(1) x N(2) x batch_size

B = size(C,2);

C = reshape(C, Nc(1), Nc(2), B);

CK = zeros(N(1), N(2), B);

CK(1:Nc(1),1:Nc(2),:) = C;

CK(Nc(1)+1:N(1),1:Nc(2),:) = ...
    C(Nc(1)-1:-1:2,:,:);

CK(:,Nc(2)+1:N(2),:) = ...
    CK(:,Nc(2)-1:-1:2,:);

kx = 0:N(1)-1;
ky = (0:N(2)-1)';

phase_x = exp(2i*pi*kx*(N(1)/2-1)/N(1));
phase_y = exp(2i*pi*ky*(N(2)/2-1)/N(2));

phase = reshape(phase_y * phase_x, N(1), N(2), 1);

CK = CK .* conj(phase);

end

function HV = fch_jac_cos_batch(u, VC, eps, eta, Grid)
% Batched Jacobian-vector products in the reduced cosine basis.
%
% VC: Nc x B
% HV: Nc x B

N = prod(Grid.N);
Nx = Grid.N(1);
Ny = Grid.N(2);
Nc = Grid.Nc;
B = size(VC,2);

% Expand all directions simultaneously.
V = expand_cos_batch(VC, Grid.N, Nc);

k2 = reshape(Grid.k2, Nx, Ny, 1);

[~,dF,d2F] = SSAV_FCH_helpers.compute_F(u,0);
d3F = 6*u;

% Base-state chemical potential terms.
% what = -eps^2*Grid.k2.*fftn(u)/N;
what = -eps^2*Grid.k2.*fftn(u)/N - fftn(dF)/N;

% Base-state w.
w = real(ifft2(what*N));

% Batched perturbations in physical space.
dv = real(ifft2(N*V));

% First Jacobian operation.
dwhat = -eps^2*k2.*V ...
        - fft2(d2F.*dv)/N;

dw = real(ifft2(N*dwhat));

% Second Jacobian operation.
HV_full = -eps^2*k2.*dwhat ...
          - fft2(d2F.*dw)/N ...
          - fft2(d3F.*dv.*w)/N ...
          + eta*dwhat;

HV_full = -k2.*HV_full;

% Reduce back to independent cosine coefficients.
HV = reduce_cos_batch(HV_full, Grid.N, Nc);

end


function [c, resid_hist] = gradient_descent_cos(c, eps, eta, Grid, maxit, tol)
% Semi-implicit ("stabilized") gradient descent toward a genuine FCH
% steady state at fixed mass, starting from c.
%
% compute_mu_cos(c) is (proportional to) the mass-conserving L2 gradient
% of the energy. Its linear part is 6th-order in derivatives and very
% stiff (eps^4*k^6), so a naive explicit step would need an impractically
% tiny dtau for stability. Instead the linear part is treated implicitly
% -- cheap here since it's diag1onal in this cosine/Fourier basis -- while
% the nonlinear remainder is explicit, with adaptive step-size control:
% grow dtau on an accepted (energy-decreasing) step, halve and retry on
% any step that would increase the energy. The mean/mass mode needs no
% special handling: both the linear operator and compute_mu are
% structurally zero there (Grid.k2(1)=0), so c(1) never moves.

N = prod(Grid.N);
k2r = Grid.k2(1:Grid.Nc(1), 1:Grid.Nc(2));
k2r = k2r(:);
Lop = -eps^4*k2r.^3 - eta*eps^2*k2r.^2;

ck = expand_cos(c, Grid.N, Grid.Nc);
u = real(ifftn(ck * N));
E = SSAV_FCH_helpers.compute_E_direct(u, ck*N, eps, eta, Grid);

dtau = 1e-3;
dtau_min = 1e-8;
resid_hist = zeros(maxit, 1);
res_trial_hist = zeros(maxit,1);
energy_diff_hist = zeros(maxit,1);
dtau_hist = zeros(maxit,1);

for it = 1:maxit
    mu = compute_mu_cos(c, eps, eta, Grid);
    resid_hist(it) = norm(mu(2:end));

    if mod(it, 100) == 0
        fprintf("  gradient descent it %d: norm(mu)=%e  dtau=%e\n", it, resid_hist(it), dtau);
    end

    if resid_hist(it) < tol
        resid_hist = resid_hist(1:it);
        return
    end

    % Near a critical point the true energy decrease per step shrinks with
    % the (already small) residual, and can end up smaller than the
    % floating-point noise in the energy evaluation itself -- the
    % step-halving would otherwise shrink dtau toward underflow forever
    % without making progress. Once dtau bottoms out, stop early and let
    % Newton (which uses proper second-order information) finish the job
    % from here rather than wasting iterations.
    if dtau < dtau_min
        fprintf("  gradient descent stalled at it %d (dtau underflowed): norm(mu)=%e -- stopping early, handing off to Newton\n", ...
            it, resid_hist(it));
        resid_hist = resid_hist(1:it);
        return
    end

    c_trial = (c + dtau*(mu - Lop.*c)) ./ (1 - dtau*Lop);
    ck_trial = expand_cos(c_trial, Grid.N, Grid.Nc);
    u_trial = real(ifftn(ck_trial * N));
    E_trial = SSAV_FCH_helpers.compute_E_direct(u_trial, ck_trial*N, eps, eta, Grid);

    mu_trial = compute_mu_cos(c_trial, eps, eta, Grid);

    res_trial_hist(it) = norm(mu_trial(2:end));
    energy_diff_hist(it) = E_trial - E;
    dtau_hist(it) = dtau;

    if E_trial > E
        dtau = dtau * 0.5;
        continue
    end

    c = c_trial;
    E = E_trial;
    dtau = dtau * 1.1;
end

end

function Jv = reduced_Jv(u, v, eps, eta, Grid)

vc = [0; v];
Jvc = fch_jac_cos(u, vc, eps, eta, Grid);
Jv = Jvc(2:end);

end

function [c, resid_hist] = newton_polish_cos(c, m, eps, eta, Grid, maxit, tol)
% Plain, fixed-mass Newton polish: solve compute_mu_cos(c) = 0 on rows
% 2:end (row 1 is structurally always zero -- the mean-mode redundancy
% from Grid.k2(1)=0 -- so there's nothing to solve for there), holding
% c(1) = m fixed throughout. There's no arclength/tangent row here,
% unlike extend_branch's corrector: this just refines a single point
% before continuation starts, it doesn't step along the branch.
%
% This exists because gradient_descent_cos, despite being globally
% robust, can plateau well short of full convergence -- a genuine
% limitation of that simple first-order scheme (more iterations or a much
% smaller step-size floor don't move the plateau at all, since it isn't a
% budget or step-size problem). Newton converges much faster once
% reasonably close to a root, which is exactly the regime gradient
% descent's plateau should leave us in.
N = prod(Grid.N);
Nc = prod(Grid.Nc);
c(1) = m;
resid_hist = zeros(maxit, 1);

for it = 1:maxit
    mu = compute_mu_cos(c, eps, eta, Grid);
    resid_hist(it) = norm(mu(2:end));

    fprintf('Newton polish %3d: residual = %.3e\n', it, norm(mu(2:end)));

    if resid_hist(it) < tol
        resid_hist = resid_hist(1:it);
        return
    end

    ck = expand_cos(c, Grid.N, Grid.Nc);
    u = real(ifftn(ck * N));
    % % J = fch_jac_matrix_cos(u, c, eps, eta, Grid);
    % % A = J(2:end, 2:end);
    % % 
    % % dc = zeros(Nc, 1);
    % % dc(2:end) = J(2:end, 2:end) \ (-mu(2:end));
    % % 
    % % relres = norm(A*dc(2:end) + mu(2:end)) / max(norm(mu(2:end)), 1e-14);
    % % 
    % % fprintf('direct relres = %.3e\n', relres);
    % % 
    % % fprintf('  rcond(A) = %.3e, direct relres = %.3e\n', ...
    % %     rcond(A), relres);

    Jfun = @(v) reduced_Jv(u, v, eps, eta, Grid);

    k2 = Grid.k2(1:Grid.Nc(1), 1:Grid.Nc(2));
    k2 = k2(:);
    k2 = k2(2:end); 

    pdiag1 = eps^4*k2.^3 + eta*eps^2*k2.^2;

    % Avoid division by zero or excessively small entries.
    pmin = 1e-10 * max(1, max(abs(pdiag1)));
    pdiag1 = max(abs(pdiag1), pmin);

    Mfunc = @(v) v ./ pdiag1;
    
    [dc, flag, relres, iter] = gmres(Jfun, -mu(2:end), 50, 1e-8, 200, Mfunc);

    if flag ~= 0
        warning('Matrix-free GMRES did not converge');
    end

    % if flag ~= 0 || ~all(isfinite(dc))
    %     error('Matrix-free GMRES failed. Inspect the preconditioner and conditioning.');
    % end


    dc = [0; dc];

    c = c + dc;     % c(1) unchanged: dc(1) = 0, mass stays exactly m

end

end

function [data_out, u_vals_out, stability_out, diag1] = extend_branch(c, m, u, t, eps, eta, Grid, ...
    ds_start, ds_max, max_steps, m_bounds, loop_tol, stab_every)
% Extends the FCH continuation branch from (c, m) along tangent t.
%
% Arclength is measured in the weighted norm
%   ||(c, m)||^2 = sum(Grid.wc .* c.^2) + m^2  =  mean((u - m)^2) + m^2
% (see Grid.wc in the main function), so ds is an RMS change of the profile.
%
% Step size is adaptive, keyed off how many Newton iterations the
% corrector needed:
%   - if the corrector fails to converge within its iteration cap, the
%     step is REJECTED: ds is quartered and the same predictor/corrector
%     is retried from the last accepted point (never advances on a
%     failed step);
%   - on an accepted step, ds grows after a fast (<=3 iteration)
%     convergence, shrinks after a slow (>=10 iteration) one, and is left
%     alone in between.
%
% A converged Newton step is also rejected (same quarter-ds retry as an
% outright failure) if the actual displacement is wildly disproportionate
% to what was requested/recently seen -- severe local ill-conditioning can
% let Newton converge to a technically-valid but physically wrong root
% (i.e. the wrong branch), and this can happen anywhere along the branch,
% not just where the history so far has been badly behaved.
%
% Stops when:
%   - m leaves [m_bounds(1), m_bounds(2)] -- folds can send either
%     direction's branch past either boundary (an "increasing m" branch
%     can fold over and start decreasing, and vice versa), so this is
%     checked as an absolute two-sided bound, not relative to which
%     direction we started extending in, or
%   - the branch closes into a loop: the current (c, m) state comes back
%     within loop_tol of the starting point, after having moved at least
%     4*loop_tol away from it first (so this can't fire immediately), or
%   - max_steps is reached, or
%   - ds underflows while retrying a rejected step (a robustness stop), or
%   - the tangent solve fails even with a fresh preconditioner.
%
% stability_out is a 1xK vector aligned with data_out's columns: +1 where
% the point is linearly stable under the mass-conserving flow u_t = mu
% (every eigenvalue of the Jacobian, restricted to the mass-conserving
% subspace J(2:end,2:end), has negative real part), -1 otherwise, 0 where
% it was not checked (only every stab_every-th point is; 0 = never). Just
% the sign is kept, not the full spectrum, to keep this cheap to store.
%
% diag1 is a struct with fields stop_reason (string), steps (number of
% accepted steps taken), final_ds (ds at the point extension stopped),
% gmres_its (total GMRES iterations) and prec_builds (preconditioner
% factorizations).

N = prod(Grid.N);
Nc = prod(Grid.Nc);
ck = expand_cos(c, Grid.N, Grid.Nc);
E = SSAV_FCH_helpers.compute_E_direct(u, ck*N, eps, eta, Grid);
data_out = [m; E];
u_vals_out = cell(1, 1);
u_vals_out{1} = u;

J0 = fch_jac_matrix_cos(u, c, eps, eta, Grid);
stability_out = 2*all(real(eig(J0(2:end,2:end))) < 0) - 1;

% corrector settings (see the corrector loop below)
res_tol = 1e-8;         % converged when norm(b) < res_tol
newton_max = 12;        % iterations before the step is rejected
gm.restart = 40;        % GMRES iterations before the preconditioner is rebuilt
gm.tol = 1e-7;          % GMRES relative residual
gm.stale_its = 10;      % a solve needing more iterations marks the preconditioner stale
P = build_preconditioner(J0, t, Grid);     % from the dense Jacobian at the start
n_gmres = 0;
n_builds = 1;

c0 = c;
m0 = m;
ds = ds_start;
ds_min = ds_start * 1e-2;
s_accum = 0;
left_start = false;     % set once the branch has moved 4*loop_tol away from the start
prev_disp = NaN;    % no reference displacement yet for the very first step

diag1.stop_reason = 'max_steps_reached';    % default; overridden below if
diag1.steps = max_steps;                    % something else stops us first
diag1.final_ds = ds;

for step = 1:max_steps

    accepted = false;
    while ~accepted

        % predictor
        c_curr = c + ds * t(1:end-1);
        m_curr = m + ds * t(end);
        ck_curr = expand_cos(c_curr, Grid.N, Grid.Nc);
        u_curr = real(ifftn(ck_curr * N));

        % corrector: Newton on the bordered system, with the linear solves
        % done by preconditioned GMRES (solve_bordered below).
        %   - A step counts as converged only when the residual norm(b) is
        %     below res_tol.
        %   - Each Newton update is damped by a backtracking line search
        %     (alpha = 1, 1/2, 1/4, ...) until norm(b) decreases.
        %   - It fails (-> rejected step and smaller ds, below) when GMRES
        %     fails even with a freshly built preconditioner, the line
        %     search cannot reduce norm(b), or newton_max iterations have
        %     been used.
        its = 0;
        success = false;
        S_curr = fch_jac_prep(u_curr, eps, eta, Grid);
        b = bordered_residual(c_curr, m_curr, c, m, t, ds, eps, eta, Grid);

        while true

            bnorm = norm(b);

            if ~isfinite(bnorm)
                break       % reject the step
            end

            if bnorm < res_tol
                success = true;
                break
            end

            if its >= newton_max
                break       % too slow: reject the step
            end

            Gop = @(v) G_matrix_free(v, S_curr, Grid, Nc, t);
            build_J = @() fch_jac_matrix_cos(u_curr, c_curr, eps, eta, Grid);
            [dx, P, ok, nlin, nb] = solve_bordered(Gop, -b, P, build_J, t, Grid, gm);
            n_gmres = n_gmres + nlin;
            n_builds = n_builds + nb;
            if ~ok
                fprintf('  GMRES failed at step %d, Newton iteration %d\n', step, its);
                break       % reject the step
            end

            % backtracking line search on norm(b)
            alpha = 1;
            line_search_ok = false;
            for ls = 1:12
                c_trial = c_curr + alpha*dx(1:Nc);
                m_trial = m_curr + alpha*dx(end);
                b_trial = bordered_residual(c_trial, m_trial, c, m, t, ds, eps, eta, Grid);
                if norm(b_trial) < bnorm
                    line_search_ok = true;
                    break
                end
                alpha = alpha / 2;
            end

            if ~line_search_ok
                fprintf('  Line search failed at step %d, Newton iteration %d\n', step, its);
                break       % reject the step
            end

            c_curr = c_trial;
            m_curr = m_trial;
            b = b_trial;
            u_curr = real(ifftn(expand_cos(c_curr, Grid.N, Grid.Nc) * N));
            S_curr = fch_jac_prep(u_curr, eps, eta, Grid);
            its = its + 1;

        end

        % Even when Newton nominally converges, severe local
        % ill-conditioning can let it converge onto a completely
        % different (wrong) branch instead of the intended nearby point.
        % Warning sign: the actual displacement is wildly disproportionate
        % to the requested ds / the last accepted step's displacement
        % (whichever is larger, so this doesn't false-positive right after
        % ds has legitimately grown). Iteration count alone isn't used
        % here -- near a fold, genuinely correct convergence can just take
        % many iterations, so that on its own isn't a reliable sign of
        % having landed on the wrong branch. A large jump is treated as a
        % rejected step, exactly like an outright convergence failure.
        this_disp = sqrt(sum(Grid.wc .* (c_curr - c).^2) + (m_curr - m)^2);
        jump_ref = max(ds, prev_disp);
        suspicious = success && ~isnan(prev_disp) && this_disp > 10*jump_ref;

        if success && ~suspicious
            accepted = true;
            prev_disp = this_disp;
        else
            if suspicious
                fprintf(['  extend_branch: rejecting suspicious step at step %d ' ...
                    '(its=%d, disp=%e vs ref=%e) -- likely branch switch\n'], ...
                    step, its, this_disp, jump_ref);
            end
            
            % Newton failed to converge within the iteration cap, or the
            % step looked suspicious above -- reject the step (don't
            % advance), shrink ds, and retry from the same last-accepted
            % point.
            ds = ds / 4;
            if ds < ds_min
                fprintf('  extend_branch: ds underflowed at step %d -- stopping\n', step);
                diag1.stop_reason = 'ds_underflow';
                diag1.steps = step - 1;
                diag1.final_ds = ds;
                diag1.gmres_its = n_gmres;
                diag1.prec_builds = n_builds;
                return
            end
        end
    end

    % commit the accepted step
    c = c_curr;
    ck = expand_cos(c, Grid.N, Grid.Nc);
    u = u_curr;
    m = m_curr;
    s_accum = s_accum + ds;

    E = SSAV_FCH_helpers.compute_E_direct(u, ck * N, eps, eta, Grid);
    data_out = [data_out, [m; E]];
    u_vals_out{end+1} = u; %#ok<AGROW>

    % Dense Jacobian at the accepted point, only where it is needed: for
    % the stability check (every stab_every-th point), or because the
    % preconditioner has gone stale. Either way it then refreshes the
    % preconditioner, with the arclength row of the tangent system below.
    check_stab = stab_every > 0 && mod(step, stab_every) == 0;
    J_acc = [];
    if check_stab || P.stale
        J_acc = fch_jac_matrix_cos(u, c, eps, eta, Grid);
        P = build_preconditioner(J_acc, t, Grid);
        n_builds = n_builds + 1;
    end
    if check_stab
        is_stable = all(real(eig(J_acc(2:end,2:end))) < 0);
        stability_out(end+1) = 2*is_stable - 1; %#ok<AGROW>
    else
        stability_out(end+1) = 0; %#ok<AGROW>  not checked
    end

    % Adaptive step-size control based on how many Newton iterations it
    % took, graduated rather than a hard binary grow/shrink -- a step that
    % converges in 9 iterations is "successful but slower than ideal" and
    % should ease off gently, not get treated the same as one that took 4,
    % nor get the same sharp cut as one that took 15. The harshest cuts
    % are reserved for genuine non-convergence, handled separately above
    % (reject-and-quarter-ds retry).
    if its <= 3
        ds = min(ds * 1.5, ds_max);     % fast convergence -> grow
    elseif its <= 6
        % comfortably within the normal range -- leave ds alone
    elseif its <= 9
        ds = max(ds * 0.75, ds_min);    % converging, but slower than ideal
    else
        ds = max(ds * 0.5, ds_min);     % slow convergence -> shrink more
    end

    if mod(step, 100) == 0
        fprintf('  step %5d: m=%.6f  E=%.6f  its=%3d  ds=%e\n', step, m, E, its, ds);
    end

    % stop if m has left [m_bounds(1), m_bounds(2)] -- checked as an
    % absolute two-sided bound (not relative to m0/which direction we
    % started extending in), since a fold can send either direction's
    % branch past either boundary.
    if m <= m_bounds(1) || m >= m_bounds(2)
        fprintf('  extend_branch: m left [%.4f, %.4f] (m=%.6f) at step %d\n', ...
            m_bounds(1), m_bounds(2), m, step);
        diag1.stop_reason = 'm_bound_reached';
        diag1.steps = step;
        diag1.final_ds = ds;
        break
    end

    % stop if the branch has closed into a loop back to the start:
    % same weighted norm as the steps, and armed once the branch has moved
    % 4*loop_tol away (a fixed arclength threshold before testing can be
    % longer than one lap, so a short loop ran around more than once)
    dist_to_start = sqrt(sum(Grid.wc .* (c - c0).^2) + (m - m0)^2);
    left_start = left_start || dist_to_start > 4*loop_tol;
    if left_start
        if dist_to_start < loop_tol
            fprintf('  extend_branch: closed loop detected at step %d (dist to start=%e, s=%.4f)\n', ...
                step, dist_to_start, s_accum);
            diag1.stop_reason = 'closed_loop';
            diag1.steps = step;
            diag1.final_ds = ds;
            break
        end
    end

    % update tangent: solve the bordered system (physics rows, mass row,
    % and the old tangent as arclength row) with right-hand side e_end,
    % by GMRES at the accepted point
    Gop = @(v) G_matrix_free(v, S_curr, Grid, Nc, t);
    build_J = @() fch_jac_matrix_cos(u, c, eps, eta, Grid);
    [t_new, P, ok, nlin, nb] = solve_bordered(Gop, [zeros(Nc, 1); 1], P, build_J, t, Grid, gm);
    n_gmres = n_gmres + nlin;
    n_builds = n_builds + nb;
    if ~ok
        fprintf('  extend_branch: tangent solve failed at step %d -- stopping\n', step);
        diag1.stop_reason = 'tangent_failed';
        diag1.steps = step;
        diag1.final_ds = ds;
        break
    end
    t = t_new / sqrt(sum(Grid.wc .* t_new(1:end-1).^2) + t_new(end)^2);

end

if strcmp(diag1.stop_reason, 'max_steps_reached')
    diag1.final_ds = ds;
end
diag1.gmres_its = n_gmres;
diag1.prec_builds = n_builds;

end

function y = G_matrix_free(v, S, Grid, Nc, t)
% Bordered Jacobian times v = [dc; dm]: physics rows J(2:end,:)*dc, the
% mass row dc(1) - dm, and the weighted arclength row. S is the base-state
% data from fch_jac_prep.

dc = v(1:Nc);
dm = v(end);

q = fch_jac_apply(S, dc, Grid);

y = [q(2:end);
     dc(1) - dm;
     sum(Grid.wc .* t(1:Nc) .* dc) + t(end)*dm];

end

function S = fch_jac_prep(u, eps, eta, Grid)
% The parts of the Jacobian that depend only on the base state u: computed
% once per Newton iterate instead of in every matrix-vector product.

N = prod(Grid.N);
[~, dF, d2F] = SSAV_FCH_helpers.compute_F(u, 0);
what = -eps^2*Grid.k2.*fftn(u)/N - fftn(dF)/N;
w = real(ifftn(what*N));

S.d2F = d2F;
S.d3Fw = 6*u.*w;        % W'''(u) * w
S.eps = eps;
S.eta = eta;

end

function Hv = fch_jac_apply(S, vc, Grid)
% Jacobian times one reduced cosine vector vc. Same as fch_jac_cos, with
% the base-state terms taken from S = fch_jac_prep(u, ...).

N = prod(Grid.N);
v = expand_cos(vc, Grid.N, Grid.Nc);
dv = real(ifftn(N*v));

dwhat = -S.eps^2*Grid.k2.*v - fftn(S.d2F.*dv)/N;
dw = real(ifftn(N*dwhat));

Hv = -S.eps^2*Grid.k2.*dwhat - fftn(S.d2F.*dw)/N - fftn(S.d3Fw.*dv)/N + S.eta*dwhat;
Hv = reduce_cos(-Grid.k2.*Hv, Grid.N, Grid.Nc);

end

function b = bordered_residual(c_try, m_try, c, m, t, ds, eps, eta, Grid)
% Residual of the bordered system at (c_try, m_try): physics rows, mass
% row, and the arclength condition relative to the last accepted (c, m).

Nc = numel(c);
F = compute_mu_cos(c_try, eps, eta, Grid);
b = [F(2:end);
     c_try(1) - m_try;
     sum(Grid.wc .* t(1:Nc) .* (c_try - c)) + (m_try - m)*t(end) - ds];

end

function P = build_preconditioner(J, t, Grid)
% LU factorization of the bordered matrix built from a dense Jacobian J
% and tangent t. The bordered matrix stays nonsingular at folds, so this
% preconditioner needs no special case there.

Nc = size(J, 1);
e1 = zeros(1, Nc);   e1(1) = 1;
P.dec = decomposition([J(2:end,:), zeros(Nc-1, 1);
                       e1,          -1;
                       (Grid.wc .* t(1:Nc))', t(end)]);
P.stale = false;

end

function [x, P, ok, nits, nbuilds] = solve_bordered(Gop, rhs, P, build_J, t, Grid, gm)
% Solve G*x = rhs (G applied by Gop) with right-preconditioned GMRES:
% G*(P\y) = rhs, x = P\y. P is the factorization of the bordered matrix at
% an earlier point (build_preconditioner). If GMRES has not converged
% after gm.restart iterations, P is rebuilt from build_J() -- the dense
% Jacobian at the current point -- and the solve is repeated once. A solve
% that needs more than gm.stale_its iterations marks P stale, so that the
% caller rebuilds it at the next accepted point.

nits = 0;
nbuilds = 0;
for attempt = 1:2
    [y, flag, ~, iter] = gmres(@(z) Gop(P.dec \ z), rhs, gm.restart, gm.tol, 1);
    nits = nits + iter(2);
    x = P.dec \ y;
    ok = flag == 0 && all(isfinite(x));
    if ok
        P.stale = P.stale || iter(2) > gm.stale_its;
        return
    end
    if attempt == 1
        P = build_preconditioner(build_J(), t, Grid);
        nbuilds = nbuilds + 1;
    end
end

end

function val = get_opt(opts, name, default)
% opts.(name) if it is set, otherwise default
if isfield(opts, name) && ~isempty(opts.(name))
    val = opts.(name);
else
    val = default;
end
end

function [u, E, diagnostics] = relax_FCH_func_2D( ...
    u0, m0, eps, eta, Grid, opts)
% RELAX_FCH_FUNC_2D
% Relax an initial FCH profile to a steady state at fixed mass.
% Does NOT perform pseudo-arclength continuation.

if nargin < 6
    opts = struct();
end

N = prod(Grid.N);

Ncx = Grid.N(1)/2 + 1;
Ncy = Grid.N(2)/2 + 1;
Grid.Nc = [Ncx, Ncy];

% Convert initial condition to reduced cosine coefficients.
ck = fftn(u0)/N;
c = reduce_cos(ck, Grid.N, Grid.Nc);

% Enforce exact mass.
c(1) = m0;

% Gradient descent.
gd_maxit = get_opt(opts, 'gd_maxit', 5000);
gd_tol = get_opt(opts, 'gd_tol', 1e-3);

[c, gd_resid] = gradient_descent_cos( ...
    c, eps, eta, Grid, gd_maxit, gd_tol);

% Fixed-mass Newton refinement.
polish_maxit = get_opt(opts, 'polish_maxit', 100);
polish_tol = get_opt(opts, 'polish_tol', 1e-8);

[c, polish_resid] = newton_polish_cos( ...
    c, m0, eps, eta, Grid, polish_maxit, polish_tol);

% Reconstruct physical solution.
ck = expand_cos(c, Grid.N, Grid.Nc);
u = real(ifftn(ck*N));

% Calculate energy.
E = SSAV_FCH_helpers.compute_E_direct( ...
    u, ck*N, eps, eta, Grid);

% Final steady-state residual.
mu = compute_mu_cos(c, eps, eta, Grid);
residual = norm(mu(2:end));

diagnostics.gd_resid = gd_resid;
diagnostics.polish_resid = polish_resid;
diagnostics.final_residual = residual;
diagnostics.mass = mean(u(:));
diagnostics.energy = E;

fprintf('\nRelaxation complete:\n');
fprintf('  Mass       = %.10f\n', mean(u(:)));
fprintf('  Energy     = %.12f\n', E);
fprintf('  Residual   = %.4e\n', residual);

end
