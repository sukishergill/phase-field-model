% OptimizeSpotStripeDomain.m
%
% Independently optimize stripe period and hexagonal spot spacing.
% Uses gradient descent + Newton relaxation only.
% No pseudo-arclength continuation.

clearvars -except sst_m0 sst_N

if ~exist('sst_m0','var'), sst_m0 = 0.57; end
if ~exist('sst_N','var'), sst_N = 56; end

m0 = sst_m0;
N = sst_N;

eps = 0.18;
eta = eps^2;

Lbounds = [0.5*pi, 2*pi];
nscan = 9;

patterns = {'stripe','hex spots'};

Lopts = zeros(2,1);
Eopts = zeros(2,1);

results = struct();

opts.relax_only = true;

opts.gd_tol = 1e-3;
opts.polish_tol = 1e-8;

for q = 1:2

    pattern = patterns{q};

    fprintf('\n====================================\n');
    fprintf('Optimizing %s\n', pattern);
    fprintf('====================================\n');

    % Coarse domain-size scan
    Lscan = linspace(Lbounds(1),Lbounds(2),nscan);
    Escan = zeros(size(Lscan));

    for j = 1:nscan

        Escan(j) = evaluate_domain( ...
            Lscan(j),pattern,m0,N,eps,eta,opts);

        fprintf('L = %.5f, E = %.12f\n', ...
            Lscan(j),Escan(j));

    end

    % Find the lowest coarse-grid energy
    [~,jmin] = min(Escan);

    if jmin == 1 || jmin == nscan
        warning(['Minimum at search boundary. ', ...
                 'Expand Lbounds before refining.']);
        Lopts(q) = Lscan(jmin);
        Eopts(q) = Escan(jmin);
    else

        % Refine around the coarse minimum
        Llo = Lscan(jmin-1);
        Lhi = Lscan(jmin+1);

        objective = @(L) evaluate_domain( ...
            L,pattern,m0,N,eps,eta,opts);

        [Lopts(q),Eopts(q)] = fminbnd( ...
            objective,Llo,Lhi);

    end

    results(q).pattern = pattern;
    results(q).Lscan = Lscan;
    results(q).Escan = Escan;
    results(q).Lopt = Lopts(q);
    results(q).Eopt = Eopts(q);

end

% Display results
fprintf('\n\n========== OPTIMAL DOMAINS ==========\n');

fprintf('Stripe period  = %.8f\n',Lopts(1));
fprintf('Spot spacing   = %.8f\n',Lopts(2));

fprintf('Stripe energy  = %.12f\n',Eopts(1));
fprintf('Spot energy    = %.12f\n',Eopts(2));

% Plot energy versus domain size
figure('Color','w');

for q = 1:2

    subplot(1,2,q);

    plot(results(q).Lscan, ...
         results(q).Escan,'ko-', ...
         'LineWidth',1.5);

    hold on;

    plot(results(q).Lopt, ...
         results(q).Eopt,'rp', ...
         'MarkerSize',13, ...
         'MarkerFaceColor','r');

    xlabel('$L$','Interpreter','latex');
    ylabel('$E$','Interpreter','latex');
    title(results(q).pattern);

    grid on;
    box on;

end

save('SpotStripe_OptimalDomains.mat', ...
     'results','Lopts','Eopts','m0','N','eps','eta');

%% --------------------------------------------------------
function E = evaluate_domain(L,pattern,m0,N,eps,eta,opts)

    % Domain
    Lx = L;
    Ly = sqrt(3)*L;

    Grid = SSAV_FCH_helpers.generate_Grid( ...
        [Lx,Ly],[N,N],2);

    % Initial profiles
    layer = @(s) ...
        (1-tanh(s/(sqrt(2)*eps)))/2;

    frac = (1-m0)/2;

    if strcmp(pattern,'stripe')

        w = frac*Lx;

        u0 = 1-2*layer(abs(Grid.xx)-w/2);

    elseif strcmp(pattern,'hex spots')

        R = sqrt(frac*Lx*Ly/(2*pi));

        r1 = hypot(Grid.xx,Grid.yy);

        ddx = Grid.xx-Lx/2;
        ddx = ddx-Lx*round(ddx/Lx);

        ddy = Grid.yy-Ly/2;
        ddy = ddy-Ly*round(ddy/Ly);

        r2 = hypot(ddx,ddy);

        u0 = 1-2*layer(r1-R)-2*layer(r2-R);

    else
        error('Unknown pattern.');
    end

    % Enforce exact mass
    u0 = u0-mean(u0(:))+m0;

    % Relax only: no continuation
    [~,E_vals,~,diagnostics] = ...
        arclength_FCH_func_2D( ...
            u0,m0,eps,eta,Grid,opts);

    E = E_vals(end);

    % Reject unconverged solutions
    if diagnostics.final_residual > 1e-7 || ~isfinite(E)
        warning('Relaxation did not converge at L = %.6f',L);
        E = Inf;
    end

end