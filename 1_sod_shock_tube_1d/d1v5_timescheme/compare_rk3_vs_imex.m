function C = compare_rk3_vs_imex(Nx, cflImex)
%% Side-by-side run: original SSP-RK3 against IMEX-SSP2 on the same grid %%
% Runs both time schemes fresh on one grid, times them, and compares their
% accuracy against the exact Sod solution and against each other.
%
%   C = compare_rk3_vs_imex;            % 3,125 cells, IMEX at CFL 0.5 (about 3-4 min)
%   C = compare_rk3_vs_imex(6250);      % another grid (the RK3 run takes about 10 min)
%   C = compare_rk3_vs_imex(3125, 0.625);
%
% Both runs use the same physics, grid, MUSCL reconstruction and generalized-
% minmod limiter (theta = 1.2); only the time integration differs:
%   SSP-RK3    explicit transport and collision, dt = min(0.025 dx/3, tau/4)
%   IMEX-SSP2  explicit transport, implicit collision, dt = CFL dx/3
%              (Pareschi & Russo 2005; f^eq reused from the implicit stages)
% Timing uses one computational thread, as in the original report.
%
% Outputs: results/compare_Nx<N>.csv and results/compare_Nx<N>.png

    if nargin < 1 || isempty(Nx);      Nx = 3125;     end
    if nargin < 2 || isempty(cflImex); cflImex = 0.5; end
    maxNumCompThreads(1);                                   % single-core timing
    here = fileparts(mfilename('fullpath'));

    %% Run both schemes on the same grid
    fprintf('Running SSP-RK3 on %d cells (this is the slow one)...\n', Nx);
    A = d1v5_sod_timescheme(struct('Nx',Nx,'scheme','rk3_explicit','CFL',0.025));
    fprintf('Running IMEX-SSP2 on %d cells...\n', Nx);
    B = d1v5_sod_timescheme(struct('Nx',Nx,'scheme','imex_ssp2_fast','CFL',cflImex));

    %% Comparison table
    names = {'SSP-RK3 (original)', sprintf('IMEX-SSP2, CFL %.3g', cflImex)};
    runs = [A B];
    quantity = {'time step dt'; 'dt / tau'; 'time steps'; 'f^eq evaluations'; 'wall time [s]'; ...
                'L1(rho)'; 'L1(u)'; 'L1(p)'; 'L1(T)'; 'L2(rho)'; 'L2(u)'; 'L2(p)'; 'L2(T)'; ...
                'T overshoot'; 'mass change (relative)'; 'energy change (relative)'};
    val = @(r) [r.dt; r.dtOverTau; r.steps; r.nFeq; r.runTime; r.L1rho; r.L1u; r.L1p; r.L1T; ...
                r.L2rho; r.L2u; r.L2p; r.L2T; r.TpeakExcess; r.massError; r.energyError];
    vA = val(A);  vB = val(B);
    C = table(quantity, vA, vB, vB./vA, 'VariableNames', {'quantity', 'SSP_RK3', 'IMEX_SSP2', 'IMEX_over_RK3'});

    fprintf('\n%-26s %14s %14s %12s\n', 'Nx = '+string(Nx), names{1}, 'IMEX-SSP2', 'IMEX / RK3');
    for k = 1:height(C)
        fprintf('%-26s %14.4g %14.4g %12.4g\n', C.quantity{k}, C.SSP_RK3(k), C.IMEX_SSP2(k), C.IMEX_over_RK3(k));
    end
    q = {'rho','u','p','T'};
    fprintf('\nLargest difference between the two solutions (IMEX minus RK3):\n');
    for k = 1:4
        fprintf('  %-3s %.3e\n', q{k}, max(abs(B.(q{k}) - A.(q{k}))));
    end
    fprintf('\nSpeed-up: %.0fx in wall time, %.0fx larger time step.\n', A.runTime/B.runTime, B.dt/A.dt);
    writetable(C, fullfile(here,'results',sprintf('compare_Nx%d.csv',Nx)));

    %% Figure: solutions, accuracy, difference, and cost
    fig = figure('Color','w','Position',[60 60 1500 1150]);
    tl = tiledlayout(3,4,'TileSpacing','compact','Padding','compact');
    lab = {'\rho','u','p','T'};
    cRK = [0 0.447 0.741];  cIM = [0.850 0.325 0.098];   % blue = SSP-RK3, red = IMEX-SSP2
    zoom = A.x >= 9.7 & A.x <= 10.4;                        % the wave region
    every = max(1, round(nnz(zoom)/60));                    % about 60 markers per curve
    idx = find(zoom);  mk = idx(1:every:end);
    for k = 1:4
        nexttile(k); hold on; box on; grid on;
        plot(A.x(zoom), A.exact.(q{k})(zoom), 'k-', 'LineWidth', 1.2, 'DisplayName', 'exact');
        plot(A.x(mk), A.(q{k})(mk), 'o', 'Color', cRK, 'MarkerSize', 5, 'DisplayName', names{1});
        plot(B.x(mk), B.(q{k})(mk), 'x', 'Color', cIM, 'MarkerSize', 6, 'LineWidth', 1.1, 'DisplayName', names{2});
        xlabel('x'); ylabel(lab{k}); xlim([9.7 10.4]);
        if k == 1; legend('Location','northeast'); end
    end
    % Accuracy: L1 and L2 errors of each variable, both schemes side by side
    for n = 1:2
        nexttile(4 + 2*n - 1, [1 2]);
        norm = {'L1','L2'};
        E = [A.([norm{n} 'rho']) B.([norm{n} 'rho']); A.([norm{n} 'u']) B.([norm{n} 'u']); ...
             A.([norm{n} 'p'])   B.([norm{n} 'p']);   A.([norm{n} 'T']) B.([norm{n} 'T'])];
        hb = bar(categorical(lab, lab), E, 'grouped');
        hb(1).FaceColor = cRK;  hb(2).FaceColor = cIM;
        set(gca,'YScale','log'); grid on; ylim([0.3*min(E(:)) 4*max(E(:))]);
        ylabel(sprintf('%s error against exact, log scale', norm{n}));
        r = E(:,2)./E(:,1);
        text((1:4) + 0.14, E(:,2)*1.5, compose('x%.3f', r), 'HorizontalAlignment','center', 'FontSize', 9);
        title(sprintf('Accuracy: %s error (labels: IMEX / RK3)', norm{n}));
        legend(names, 'Location','northwest');
    end

    % The two solutions against each other
    nexttile(9, [1 2]); hold on; box on; grid on;
    for k = 1:4
        plot(A.x(zoom), B.(q{k})(zoom) - A.(q{k})(zoom), 'LineWidth', 1.1, 'DisplayName', lab{k});
    end
    xlabel('x'); ylabel('IMEX-SSP2 minus SSP-RK3'); xlim([9.7 10.4]); legend('Location','northwest');
    title('Difference between the two solutions');

    % Cost: wall time, time steps and f^eq evaluations
    nexttile(11, [1 2]);
    K = [A.runTime B.runTime; A.steps B.steps; A.nFeq B.nFeq];
    cats = {'wall time [s]','time steps','f^{eq} evaluations'};
    hb = bar(categorical(cats, cats), K, 'grouped');
    hb(1).FaceColor = cRK;  hb(2).FaceColor = cIM;
    set(gca,'YScale','log'); grid on; ylim([0.3*min(K(:)) 8*max(K(:))]);
    ylabel('count or seconds, log scale');
    text((1:3) - 0.14, K(:,1)*1.6, compose('%.3g', K(:,1)), 'HorizontalAlignment','center', 'FontSize', 9);
    text((1:3) + 0.14, K(:,2)*1.6, compose('%.3g', K(:,2)), 'HorizontalAlignment','center', 'FontSize', 9);
    legend(names, 'Location','northeast');
    title(sprintf('Cost: %.0fx faster, dt %.0fx larger', A.runTime/B.runTime, B.dt/A.dt));
    title(tl, sprintf('KT-D1V5 Sod, %d cells: SSP-RK3 (dt = \\tau/4) against IMEX-SSP2 (CFL %.3g)', Nx, cflImex));
    exportgraphics(fig, fullfile(here,'results',sprintf('compare_Nx%d.png',Nx)), 'Resolution', 160);
end
