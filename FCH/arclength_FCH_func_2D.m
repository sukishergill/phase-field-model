function [u_vals, E_vals, m_vals, diagnostics] = ...
    arclength_FCH_func_2D(u0, m0, eps, eta, Grid, opts)

% Pseudo-arclength continuation of 2D FCH steady states with a
% common domain scaling parameter kappa:
%
%       Lx = kappa * L_reference(1)
%       Ly = kappa * L_reference(2)
%
% Unknowns: z = [c; m; p], p = log(kappa).
%
% Equations:
%       mu_cos(c,kappa)(2:end) = 0
%       c(1) - m = 0
%       dE/dkappa = 0
%
% The original cosine representation and FCH Jacobian are retained.
% The augmented Jacobian uses finite differences for the new p and
% energy derivatives.

tic;

if nargin < 6
    opts = struct();
end

N = prod(Grid.N);

Ncx = Grid.N(1)/2 + 1;
Ncy = Grid.N(2)/2 + 1;

Grid.Nc = [Ncx, Ncy];
Nc = prod(Grid.Nc);

% Save the reference domain lengths.
L_reference = Grid.L;

% Arclength weights for the cosine coefficients.
w1 = [1; 2*ones(Ncx-2,1); 1];
w2 = [1; 2*ones(Ncy-2,1); 1];

Grid.wc = reshape(w1*w2',[],1);
Grid.wc(1) = 0;

% Initial Fourier coefficients.
ck = fftn(u0)/N;
c = reduce_cos(ck,Grid.N,Grid.Nc);
c(1) = m0;

% Initial relaxation at the original domain size, kappa = 1.
gd_maxit = get_opt(opts,'gd_maxit',5000);
gd_tol = get_opt(opts,'gd_tol',1e-3);

[c,gd_resid] = gradient_descent_cos( ...
    c,eps,eta,Grid,gd_maxit,gd_tol);

% Fixed-mass Newton polish at the initial domain size.
polish_maxit = get_opt(opts,'polish_maxit',100);
polish_tol = get_opt(opts,'polish_tol',1e-8);

[c,polish_resid] = newton_polish_cos( ...
    c,m0,eps,eta,Grid,polish_maxit,polish_tol);

% Now solve the additional stationarity condition by allowing kappa
% to vary while holding the initial mass fixed.
p0 = 0;

[c,p0,init_resid] = initialize_augmented_state( ...
    c,m0,p0,eps,eta,Grid,L_reference,opts);

kappa0 = exp(p0);

Grid = make_scaled_grid(Grid,L_reference,kappa0);

ck = expand_cos(c,Grid.N,Grid.Nc);
u = real(ifftn(N*ck));

% Initial tangent.
t0 = initialize_augmented_tangent( ...
    c,m0,p0,eps,eta,Grid,L_reference,opts);

% Continuation parameters.
ds_start = get_opt(opts,'ds_start',1e-5);
ds_max = get_opt(opts,'ds_max',0.01);
max_steps = get_opt(opts,'max_steps',5000);

m_bounds = get_opt(opts,'m_bounds',[0,1]);

stab_every = get_opt(opts,'stability_every',0);

loop_tol = ds_max;

fprintf('\n=== Extending in increasing tangent direction ===\n');

[data_inc,u_inc,stab_inc,diag_inc] = extend_augmented_branch( ...
    c,m0,p0,u,t0,eps,eta,Grid,L_reference, ...
    ds_start,ds_max,max_steps,m_bounds,loop_tol,stab_every,opts);

fprintf('\n=== Extending in decreasing tangent direction ===\n');

[data_dec,u_dec,stab_dec,diag_dec] = extend_augmented_branch( ...
    c,m0,p0,u,-t0,eps,eta,Grid,L_reference, ...
    ds_start,ds_max,max_steps,m_bounds,loop_tol,stab_every,opts);

% Splice both directions.
data = [fliplr(data_dec),data_inc(:,2:end)];

u_vals = [fliplr(u_dec),u_inc(2:end)];
stability = [fliplr(stab_dec),stab_inc(2:end)];

m_vals = data(1,:);
E_vals = data(2,:);
kappa_vals = data(3,:);

init_resid = [];

diagnostics = struct( ...
    'gd_resid',gd_resid, ...
    'polish_resid',polish_resid, ...
    'initial_augmented_resid',init_resid, ...
    't0',t0, ...
    'kappa',kappa_vals, ...
    'Lx',L_reference(1)*kappa_vals, ...
    'Ly',L_reference(2)*kappa_vals, ...
    'stability',stability, ...
    'inc',diag_inc, ...
    'dec',diag_dec);

fprintf('\nContinuation completed in %.3f seconds.\n',toc);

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

function y = G_matrix_free(v, S, u, Grid, Nc, t, kappa, eps, eta)

% Unknown perturbations
dc = v(1:Nc);
dm = v(Nc+1);
dk = v(Nc+2);

% Original FCH Jacobian
q = fch_jac_apply(S, dc, Grid);

% Profile perturbation in physical space
vc_full = expand_cos(dc, Grid.N, Grid.Nc);
dv = real(ifftn(prod(Grid.N)*vc_full));

% Energy stationarity Jacobian
[~, Gv, Gkk] = energy_kappa_jac( ...
    u, dv, kappa, eps, eta, Grid);

% Augmented Jacobian-vector product
y = [q(2:end);
     dc(1)-dm;
     Gv + Gkk*dk;
     sum(Grid.wc .* t(1:Nc).*dc) ...
       + t(Nc+1)*dm + t(Nc+2)*dk];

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

function b = bordered_residual(c_try, m_try, kappa_try, ...
    c, m, kappa, t, ds, eps, eta, Grid)

Nc = numel(c);
N = prod(Grid.N);

% Reconstruct profile
ck = expand_cos(c_try, Grid.N, Grid.Nc);
u = real(ifftn(ck*N));

% Original FCH equations
F = compute_mu_cos(c_try, eps, eta, Grid);

% Energy stationarity equation
Gk = energy_kappa_jac(u, zeros(size(u)), ...
    kappa_try, eps, eta, Grid);
Gk = Gk(1);

% Augmented arclength condition
arc = sum(Grid.wc .* t(1:Nc) .* (c_try-c)) ...
      + t(Nc+1)*(m_try-m) ...
      + t(Nc+2)*(kappa_try-kappa) - ds;

b = [F(2:end);
     c_try(1)-m_try;
     Gk;
     arc];

end

function P = build_preconditioner(J, Gc, Gkk, t, Grid)

Nc = size(J,1);

e1 = zeros(1,Nc);
e1(1) = 1;

% Augmented bordered Jacobian
A = [J(2:end,:), zeros(Nc-1,2);
     e1, -1, 0;
     Gc, 0, Gkk;
     (Grid.wc .* t(1:Nc))', t(Nc+1), t(Nc+2)];

P.dec = decomposition(A);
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
        P = build_preconditioner(build_J(), Gc, Gkk, t, Grid);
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


function GridK = make_scaled_grid(Grid,L_reference,kappa)

L_current = kappa*L_reference;

GridK = SSAV_FCH_helpers.generate_Grid( ...
    L_current,Grid.N,2);

GridK.Nc = Grid.Nc;
GridK.wc = Grid.wc;

end


function [E,Ekappa] = compute_E_kappa( ...
    u,uhat,eps,eta,Grid,kappa)

[F,dF,~] = SSAV_FCH_helpers.compute_F(u,0);

ux = real(ifft2(-1i*Grid.kxx.*uhat));
uy = real(ifft2(-1i*Grid.kyy.*uhat));

% Retain the original energy convention.
lap_u = real(ifft2(-Grid.k.^2.*uhat));

q = -eps^2*lap_u + dF;

E_density = 0.5*q.^2 ...
    - eta*(0.5*eps^2*(ux.^2+uy.^2)+F);

E = mean(E_density,'all');

% Partial derivative at fixed Fourier coefficients.
Ekappa = (eps^2/kappa)*mean( ...
    2*q.*lap_u + eta*(ux.^2+uy.^2),'all');

end


function [E,Ekappa,u,ck] = evaluate_augmented_state( ...
    c,p,eps,eta,Grid,L_reference)

kappa = exp(p);

GridK = make_scaled_grid(Grid,L_reference,kappa);

ck = expand_cos(c,Grid.N,Grid.Nc);

N = prod(Grid.N);
uhat = N*ck;
u = real(ifftn(uhat));

[E,Ekappa] = compute_E_kappa( ...
    u,uhat,eps,eta,GridK,kappa);

end


function [mu,Ekappa,E] = augmented_physics( ...
    c,p,eps,eta,Grid,L_reference)

kappa = exp(p);
GridK = make_scaled_grid(Grid,L_reference,kappa);

ck = expand_cos(c,Grid.N,Grid.Nc);

N = prod(Grid.N);
u = real(ifftn(N*ck));

mu = compute_mu_cos(c,eps,eta,GridK);

[E,Ekappa] = compute_E_kappa( ...
    u,N*ck,eps,eta,GridK,kappa);

end

function [c,p,resid_hist] = initialize_augmented_state( ...
    c,m,p,eps,eta,Grid,L_reference,opts)

Nc = numel(c);

maxit = get_opt(opts,'augmented_init_maxit',30);
tol = get_opt(opts,'augmented_init_tol',1e-8);

fd_step = get_opt(opts,'fd_step',1e-5);

c(1) = m;
resid_hist = zeros(maxit,1);

for it = 1:maxit

    [mu,Ekappa] = augmented_physics( ...
        c,p,eps,eta,Grid,L_reference);

    R = [mu(2:end);Ekappa];

    resid_hist(it) = norm(R);

    fprintf('Initial augmented Newton %3d: residual = %.3e, kappa = %.8f\n', ...
        it,resid_hist(it),exp(p));

    if resid_hist(it) < tol
        resid_hist = resid_hist(1:it);
        return
    end

    % Unknowns are c(2:end) and p.
    x = [c(2:end);p];

    J = finite_difference_jacobian( ...
        @(xx) initial_residual(xx,c,m,eps,eta,Grid,L_reference), ...
        x,fd_step);

    dx = -J\R;

    % Backtracking.
    alpha = 1;
    accepted = false;

    for ls = 1:12

        xtrial = x + alpha*dx;

        ctrial = c;
        ctrial(2:end) = xtrial(1:end-1);
        ctrial(1) = m;

        ptrial = xtrial(end);

        [mut,Et] = augmented_physics( ...
            ctrial,ptrial,eps,eta,Grid,L_reference);

        Rt = [mut(2:end);Et];

        if norm(Rt) < norm(R)
            c = ctrial;
            p = ptrial;
            accepted = true;
            break
        end

        alpha = alpha/2;
    end

    if ~accepted
        error(['Initial augmented Newton failed its line search. ', ...
               'Try a better initial profile or a different initial domain size.']);
    end

end

error('Initial augmented Newton did not converge.');

end


function R = initial_residual(x,c_template,m,eps,eta,Grid,L_reference)

c = c_template;
c(1) = m;
c(2:end) = x(1:end-1);

p = x(end);

[mu,Ekappa] = augmented_physics( ...
    c,p,eps,eta,Grid,L_reference);

R = [mu(2:end);Ekappa];

end


function t = initialize_augmented_tangent( ...
    c,m,p,eps,eta,Grid,L_reference,opts)

Nc = numel(c);
fd_step = get_opt(opts,'fd_step',1e-5);

GridK = make_scaled_grid(Grid,L_reference,exp(p));

ck = expand_cos(c,Grid.N,Grid.Nc);
u = real(ifftn(prod(Grid.N)*ck));

Jmu = fch_jac_matrix_cos(u,c,eps,eta,GridK);

% Derivative of mu with respect to p.
hp = fd_step;
[~, mup] = augmented_physics(c,p+hp,eps,eta,Grid,L_reference);
[~, mum] = augmented_physics(c,p-hp,eps,eta,Grid,L_reference);

mu_p = (mup-mum)/(2*hp);

% Derivatives of E_kappa with respect to c and p.
energy_c = zeros(1,Nc);

for j = 1:Nc
    h = fd_step*max(1,abs(c(j)));

    cp = c;
    cm = c;

    cp(j) = cp(j)+h;
    cm(j) = cm(j)-h;

    [~,Ep] = augmented_physics(cp,p,eps,eta,Grid,L_reference);
    [~,Em] = augmented_physics(cm,p,eps,eta,Grid,L_reference);

    energy_c(j) = (Ep-Em)/(2*h);
end

[~,Ep] = augmented_physics(c,p+hp,eps,eta,Grid,L_reference);
[~,Em] = augmented_physics(c,p-hp,eps,eta,Grid,L_reference);

energy_p = (Ep-Em)/(2*hp);

% Unknown ordering: [c; m; p].
B = [Jmu(2:end,:), zeros(Nc-1,1), mu_p(2:end);
     unit_row(Nc,1), -1, 0;
     energy_c, 0, energy_p];

[~,~,V] = svd(B);

t = V(:,end);

% Orient tangent toward increasing mass if possible.
if t(Nc+1) < 0
    t = -t;
end

t = normalize_augmented_tangent(t,Grid);

end


function J = augmented_jacobian(c,m,p,eps,eta,Grid,L_reference,opts)

Nc = numel(c);
fd_step = get_opt(opts,'fd_step',1e-5);

GridK = make_scaled_grid(Grid,L_reference,exp(p));

ck = expand_cos(c,Grid.N,Grid.Nc);
u = real(ifftn(prod(Grid.N)*ck));

% Analytic Jacobian with respect to c for the steady-state equations.
Jmu = fch_jac_matrix_cos(u,c,eps,eta,GridK);

% Finite difference in p for the steady-state equations.
hp = fd_step;

mup = augmented_physics(c,p+hp,eps,eta,Grid,L_reference);
mum = augmented_physics(c,p-hp,eps,eta,Grid,L_reference);

mu_p = (mup-mum)/(2*hp);

% Energy-stationarity row.
energy_c = zeros(1,Nc);

for j = 1:Nc

    h = fd_step*max(1,abs(c(j)));

    cp = c;
    cm = c;

    cp(j) = cp(j)+h;
    cm(j) = cm(j)-h;

    [~,Ep] = augmented_physics(cp,p,eps,eta,Grid,L_reference);
    [~,Em] = augmented_physics(cm,p,eps,eta,Grid,L_reference);

    energy_c(j) = (Ep-Em)/(2*h);

end

[~,Ep] = augmented_physics(c,p+hp,eps,eta,Grid,L_reference);
[~,Em] = augmented_physics(c,p-hp,eps,eta,Grid,L_reference);

energy_p = (Ep-Em)/(2*hp);

% Physical augmented Jacobian, ordering [c; m; p].
J = [Jmu(2:end,:), zeros(Nc-1,1), mu_p(2:end);
     unit_row(Nc,1), -1, 0;
     energy_c, 0, energy_p];

end


function r = unit_row(n,j)

r = zeros(1,n);
r(j) = 1;

end


function t = normalize_augmented_tangent(t,Grid)

Nc = numel(Grid.wc);

t = t/sqrt( ...
    sum(Grid.wc.*t(1:Nc).^2) ...
    + t(Nc+1)^2 + t(Nc+2)^2);

end


function [data_out,u_out,stability_out,diag1] = ...
    extend_augmented_branch(c,m,p,u,t,eps,eta,Grid,L_reference, ...
    ds_start,ds_max,max_steps,m_bounds,loop_tol,stab_every,opts)

N = prod(Grid.N);
Nc = numel(c);

[E,~,~,~] = evaluate_augmented_state( ...
    c,p,eps,eta,Grid,L_reference);

data_out = [m;E;exp(p)];
u_out = {u};

stability_out = 0;

c0 = c;
m0 = m;
p0 = p;

ds = ds_start;
ds_min = ds_start*1e-2;

res_tol = get_opt(opts,'corrector_tol',1e-8);
newton_max = get_opt(opts,'corrector_maxit',12);

diag1.stop_reason = 'max_steps_reached';
diag1.steps = 0;
diag1.final_ds = ds;

left_start = false;

for step = 1:max_steps

    accepted = false;

    while ~accepted

        % Predictor.
        ctry = c + ds*t(1:Nc);
        mtry = m + ds*t(Nc+1);
        ptry = p + ds*t(Nc+2);

        % Corrector.
        success = false;

        for it = 1:newton_max

            [mut,Ekt] = augmented_physics( ...
                ctry,ptry,eps,eta,Grid,L_reference);

            R = [mut(2:end);
                 ctry(1)-mtry;
                 Ekt;
                 sum(Grid.wc.*t(1:Nc).*(ctry-c)) ...
                   + t(Nc+1)*(mtry-m) ...
                   + t(Nc+2)*(ptry-p)-ds];

            if norm(R) < res_tol
                success = true;
                break
            end

            Jphys = augmented_jacobian( ...
                ctry,mtry,ptry,eps,eta,Grid,L_reference,opts);

            Jarc = [Grid.wc.*t(1:Nc);t(Nc+1);t(Nc+2)]';

            J = [Jphys;Jarc];

            dx = -J\R;

            alpha = 1;
            line_ok = false;

            for ls = 1:12

                cc = ctry + alpha*dx(1:Nc);
                mm = mtry + alpha*dx(Nc+1);
                pp = ptry + alpha*dx(Nc+2);

                [muc,Ekc] = augmented_physics( ...
                    cc,pp,eps,eta,Grid,L_reference);

                Rc = [muc(2:end);
                      cc(1)-mm;
                      Ekc;
                      sum(Grid.wc.*t(1:Nc).*(cc-c)) ...
                        + t(Nc+1)*(mm-m) ...
                        + t(Nc+2)*(pp-p)-ds];

                if norm(Rc) < norm(R)
                    ctry = cc;
                    mtry = mm;
                    ptry = pp;
                    line_ok = true;
                    break
                end

                alpha = alpha/2;

            end

            if ~line_ok
                break
            end

        end

        if success
            accepted = true;
        else
            ds = ds/4;

            if ds < ds_min
                diag1.stop_reason = 'ds_underflow';
                diag1.steps = step-1;
                diag1.final_ds = ds;
                return
            end
        end

    end

    % Accept the new point.
    c = ctry;
    m = mtry;
    p = ptry;

    kappa = exp(p);

    GridK = make_scaled_grid(Grid,L_reference,kappa);

    ck = expand_cos(c,Grid.N,Grid.Nc);
    u = real(ifftn(N*ck));

    [E,Ekappa] = compute_E_kappa( ...
        u,N*ck,eps,eta,GridK,kappa);

    data_out(:,end+1) = [m;E;kappa];
    u_out{end+1} = u;

    % Stability check.
    if stab_every > 0 && mod(step,stab_every) == 0

        Jmu = fch_jac_matrix_cos(u,c,eps,eta,GridK);
        stable = all(real(eig(Jmu(2:end,2:end))) < 0);

        stability_out(end+1) = 2*stable-1;

    else
        stability_out(end+1) = 0;
    end

    % Step-size adaptation.
    if it <= 3
        ds = min(1.5*ds,ds_max);
    elseif it <= 6
        % Keep ds.
    elseif it <= 9
        ds = max(0.75*ds,ds_min);
    else
        ds = max(0.5*ds,ds_min);
    end

    if mod(step,50) == 0
        fprintf(['  step %5d: m=%.6f E=%.6f kappa=%.6f ' ...
                 'Ekappa=%.3e its=%d ds=%.3e\n'], ...
                 step,m,E,kappa,Ekappa,it,ds);
    end

    % Stop at mass bounds.
    if m <= m_bounds(1) || m >= m_bounds(2)
        diag1.stop_reason = 'm_bound_reached';
        diag1.steps = step;
        diag1.final_ds = ds;
        break
    end

    % Closed-loop detection.
    dist = sqrt( ...
        sum(Grid.wc.*(c-c0).^2) ...
        +(m-m0)^2 +(p-p0)^2);

    left_start = left_start || dist > 4*loop_tol;

    if left_start && dist < loop_tol
        diag1.stop_reason = 'closed_loop';
        diag1.steps = step;
        diag1.final_ds = ds;
        break
    end

    % Compute the new tangent as the null vector of the physical
    % augmented Jacobian.
    B = augmented_jacobian( ...
        c,m,p,eps,eta,Grid,L_reference,opts);

    [~,~,V] = svd(B);
    tnew = V(:,end);

    % Keep tangent orientation continuous.
    if dot(tnew,t) < 0
        tnew = -tnew;
    end

    t = normalize_augmented_tangent(tnew,Grid);

end

diag1.gmres_its = 0;
diag1.prec_builds = 0;
diag1.final_ds = ds;

end


function J = finite_difference_jacobian(fun,x,hbase)

r = fun(x);
J = zeros(numel(r),numel(x));

for j = 1:numel(x)

    h = hbase*max(1,abs(x(j)));

    xp = x;
    xm = x;

    xp(j) = xp(j)+h;
    xm(j) = xm(j)-h;

    J(:,j) = (fun(xp)-fun(xm))/(2*h);

end

end
