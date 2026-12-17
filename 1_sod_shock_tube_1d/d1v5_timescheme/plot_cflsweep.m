function plot_cflsweep()
%% Summary figure for the CFL sweep (results/timescheme_cflsweep.csv) %%
% (a) density L1 error relative to the original solver against CFL
% (b) wall-clock speed-up against grid size
% (c) peak-temperature overshoot against CFL on 3,125 cells
    here = fileparts(mfilename('fullpath'));
    T = readtable(fullfile(here,'results','timescheme_cflsweep.csv'),'TextType','string');
    grids = unique(T.Nx(T.scheme ~= "original rk3_explicit"))';
    sch = ["imex_ssp2_fast","imex_euler"];  nm = ["IMEX-SSP2","IMEX Euler"];  ls = ["-","--"];
    col = lines(numel(grids));
    fig = figure('Color','w','Position',[80 80 1500 460]);
    tl = tiledlayout(1,3,'TileSpacing','compact');

    ax = nexttile; hold on; box on; grid on;
    for s = 1:2
        for g = 1:numel(grids)
            r = T(T.scheme == sch(s) & T.Nx == grids(g),:);
            plot(r.CFL, r.L1rho_ratio, ls(s)+"o", 'Color', col(g,:), 'LineWidth', 1.4, ...
                 'DisplayName', sprintf('%s, %d cells', nm(s), grids(g)));
        end
    end
    yline(1,'k:','original','HandleVisibility','off');
    xline(0.625,'k-.','TVD limit 0.625','HandleVisibility','off');
    xlabel('CFL = \Deltat max|c_i| / \Deltax'); ylabel('L_1(\rho) / L_1(\rho)_{original}');
    title('(a) Density error relative to the original'); legend('Location','northwest','FontSize',7);

    ax2 = nexttile; hold on; box on; grid on;
    for cfl = [0.5 0.625]
        r = T(T.scheme == "imex_ssp2_fast" & abs(T.CFL - cfl) < 1e-9,:);
        loglog(r.Nx, r.speedup, '-o', 'LineWidth', 1.4, 'DisplayName', sprintf('IMEX-SSP2, CFL %.3g', cfl));
    end
    set(ax2,'XScale','log','YScale','log');
    xlabel('number of cells'); ylabel('speed-up over the original (wall clock)');
    title('(b) Speed-up at equal accuracy'); legend('Location','northeast');

    nexttile; hold on; box on; grid on;
    o = T(T.scheme == "original rk3_explicit" & T.Nx == 3125,:);
    for s = 1:2
        r = T(T.scheme == sch(s) & T.Nx == 3125,:);
        plot(r.CFL, r.TpeakExcess, ls(s)+"o", 'LineWidth', 1.4, 'DisplayName', nm(s));
    end
    yline(o.TpeakExcess,'k:','original','DisplayName','original');
    set(gca,'YScale','log');
    xlabel('CFL'); ylabel('peak T minus exact peak T');
    title('(c) Temperature overshoot, 3,125 cells'); legend('Location','northwest');

    title(tl,'KT-D1V5 Sod: implicit-collision time schemes against the original SSP-RK3 (\Deltat = \tau/4)');
    exportgraphics(fig, fullfile(here,'results','timescheme_cflsweep.png'), 'Resolution', 170);
end
