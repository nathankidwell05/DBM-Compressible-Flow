function plot_wedge(files, outFolder, opts)
% Results figures for saved runs of D2V9_Wedge_Solver.m, against the exact solution and NASA's
% WIND on the same grid (data/wind_benchmark.mat), written to outFolder as PNG.  Each figure has
% a switch in opts:
%   mach      Mach number colour map, rotated frame (wedge face along the bottom); WIND's beside
%             it; dashed line = exact shock                           -> *_mach.png
%   cut       pressure, density, temperature and velocity along NASA's cut at x = xCut (NASA
%             frame), straight up from the wedge surface through the shock -> *_cut_x0.80.png
%   error     the same four quantities as % difference from exact, so errors of a fraction of
%             a percent show; the band within 4 cells of the exact shock is greyed out (there
%             every captured shock is far off)                        -> *_error_x0.80.png
%   runCheck  each run's check: Mach contours, residual history (approach to steady state),
%             wall pressure against exact and WIND                    -> grid_<G>_check.png
%   perGrid   make mach, cut and error for each run alone (grid_<G>_*), against WIND on its grid
%   allGrids  make them with every run overlaid (all_grids_*), when there are two or more
%   wind      include WIND;  xCut  the cut (ft);  show  also open the figures on screen, as tabs
%             in MATLAB's Figures window
% Each grid has its own colour; this solver is solid, WIND dashed.  All quantities are relative
% to the freestream.
%   plot_wedge('B')                                          % grid B's saved run, every figure
%   plot_wedge({'results/wedge_A.mat', 'results/wedge_B.mat'}, 'figures', struct('error', false))
here = fileparts(mfilename('fullpath'));
if ischar(files) || isstring(files); files = {char(files)}; end
for k = 1:numel(files)                          % a grid letter means that grid's saved run
    if isscalar(files{k}); files{k} = fullfile(here, 'results', ['wedge_' files{k} '.mat']); end
end
if nargin < 2 || isempty(outFolder); outFolder = fullfile(here, 'figures'); end
if nargin < 3; opts = struct(); end
defaults = struct('mach', true, 'cut', true, 'error', true, 'runCheck', false, 'perGrid', true, ...
                  'allGrids', true, 'wind', true, 'show', false, 'xCut', 0.8);
for name = fieldnames(defaults)'
    if ~isfield(opts, name{1}); opts.(name{1}) = defaults.(name{1}); end
end
if ~isfolder(outFolder); mkdir(outFolder); end

wedge = 15;  gamma = 1.4;  V1 = 2.5*sqrt(gamma);   % freestream speed (rho1 = p1 = T1 = 1)
xCut = opts.xCut;                                    % the cut, ft along NASA's x axis
gridColour = containers.Map({'A', 'B', 'C', 'D'}, ...  % one hue per grid, in order
    {[0.165 0.471 0.839], [0.922 0.408 0.204], [0.106 0.686 0.478], [0.384 0.314 0.839]});
W = [];                                              % WIND fields on NASA's grids A-D
windFile = fullfile(here, 'data', 'wind_benchmark.mat');
if opts.wind && isfile(windFile); B = load(windFile, 'W'); W = B.W; end
if opts.wind && isempty(W); warning('No %s: figures made without WIND', windFile); end
runs = cellfun(@(f) load(f, 'rho', 'ux', 'uy', 'T', 'p', 'Mach', 'X', 'Y', 'xc', 'yc', 'dx', 'ex', ...
                         'gridName', 'hist', 'recon'), files);
for k = 1:numel(runs); runs(k).dy = cell_height(files{k}, runs(k).dx); end   % rectangular cells
ex = runs(1).ex;  shockAngle = ex.beta - wedge;

% Mach colour levels every 0.025, offset half a step so the freestream (2.5) and the exact
% post-shock Mach (1.874) fall mid-band: a 0.01% wobble then changes no colour.
levels = 1.7375:0.025:2.5625;
% The cut, from the wedge surface to the edge of the domain (top or outflow, rotated frame
% y = 0.6 or x = 1.0 ft), and the quantities on it
yWall = xCut*tand(wedge);  yShock = xCut*tand(ex.beta);
yTop  = floor(100*(min((0.6 + xCut*sind(wedge))/cosd(wedge), (1 - xCut*cosd(wedge))/sind(wedge)) - 0.005))/100;
assert(yShock < yTop - 0.02, 'At xCut = %.2f ft the shock leaves the domain before the cut: use 0.5-0.85', xCut);
V2 = ex.M2*sqrt(gamma*ex.T21)/V1;
Q = {'p',   'Pressure, p / p_\infty',      ex.p21;
     'rho', 'Density, \rho / \rho_\infty', ex.r21;
     'T',   'Temperature, T / T_\infty',   ex.T21;
     'V',   'Velocity, |V| / V_\infty',    V2};

nSaved = 0;
cutName = sprintf('cut_x%.2f', xCut);  errName = sprintf('error_x%.2f', xCut);
if opts.allGrids && numel(runs) > 1
    if opts.mach;  draw_mach(1:numel(runs), 'all_grids_mach.png'); end
    if opts.cut;   draw_cut(1:numel(runs), ['all_grids_' cutName '.png'], false); end
    if opts.error; draw_cut(1:numel(runs), ['all_grids_' errName '.png'], true); end
end
for k = 1:numel(runs)
    gName = runs(k).gridName;                   % (not G: cut() below uses G, shared with nested functions)
    if opts.perGrid
        if opts.mach;  draw_mach(k, ['grid_' gName '_mach.png']); end
        if opts.cut;   draw_cut(k, ['grid_' gName '_' cutName '.png'], false); end
        if opts.error; draw_cut(k, ['grid_' gName '_' errName '.png'], true); end
    end
    if opts.runCheck; draw_check(k, ['grid_' gName '_check.png']); end
end
fprintf('Saved %d figures in %s\n', nSaved, outFolder);

    function draw_mach(sel, name)
        % One row per run: ours, and WIND on the same grid where it exists.
        nCol = 1 + ~isempty(W);
        fig = figure('Color', 'w', 'Position', [60 60 760*nCol 400*numel(sel)], 'Visible', 'off');
        tl = tiledlayout(fig, numel(sel), nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
        for k = sel
            d = runs(k);  lims = {[min(d.X(:)) max(d.X(:))], [0 max(d.Y(:))]};
            ax = nexttile(tl);
            mach_tile(ax, d.X, d.Y, d.Mach, lims, sprintf('DBM, grid %s (%s ft cells)', d.gridName, cell_text(d)));
            if nCol == 2
                ax = nexttile(tl);  w = W(strcmp({W.name}, d.gridName));
                if ~isempty(w)                  % WIND's grid, turned into our rotated frame
                    xr =  w.x*cosd(wedge) + w.y*sind(wedge);  yr = -w.x*sind(wedge) + w.y*cosd(wedge);
                    mach_tile(ax, xr, yr, w.M, lims, sprintf('NASA WIND, grid %s', w.name));
                else
                    axis(ax, 'off');
                end
            end
        end
        cb = colorbar(ax);  cb.Layout.Tile = 'east';  cb.Label.String = 'Mach';
        title(tl, [label(sel) 'Mach number; dashed = exact shock']);
        finish(fig, name);
    end

    function mach_tile(ax, X, Y, M, lims, ttl)
        contourf(ax, X, Y, M, levels, 'LineColor', 'none');  hold(ax, 'on');
        plot(ax, [0 lims{1}(2)], [0 lims{1}(2)*tand(shockAngle)], 'w--', 'LineWidth', 1);   % exact shock
        axis(ax, 'equal');  xlim(ax, lims{1});  ylim(ax, lims{2});
        colormap(ax, turbo);  clim(ax, [1.75 2.55]);
        title(ax, ttl, 'FontWeight', 'normal');
        xlabel(ax, 'x along the wedge face (ft)');  ylabel(ax, 'y (ft)');
    end

    function draw_cut(sel, name, asError)
        % The four quantities along the cut: exact, each run (solid) and WIND on its grid (dashed).
        % asError: plot (value/exact - 1) in %, with the shock band greyed out and left blank, so
        % differences of a fraction of a percent are visible.
        fig = figure('Color', 'w', 'Position', [60 60 1300 850], 'Visible', 'off');
        tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        band = yShock + [-1 1]*4*max([runs(sel).dx, runs(sel).dy]);   % the captured shock, about 3 cells wide
        for q = 1:4
            ax = nexttile(tl);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
            exact = @(y) Q{q, 3}*(y < yShock) + (y >= yShock);
            if asError
                patch(ax, band([1 2 2 1]), [-50 -50 50 50], [0.9 0.9 0.9], 'EdgeColor', 'none', ...
                      'HandleVisibility', 'off');
                plot(ax, [yWall yTop], [0 0], 'k-', 'LineWidth', 2.2, 'DisplayName', 'Exact');
            else
                plot(ax, [yWall yShock yShock yTop], [Q{q, 3} Q{q, 3} 1 1], 'k-', 'LineWidth', 2.2, 'DisplayName', 'Exact');
            end
            for k = sel
                c = gridColour(runs(k).gridName);
                [y, v] = cut(runs(k), Q{q, 1});
                plot(ax, y, shown(y, v), '-', 'Color', c, 'LineWidth', 1.6, ...
                     'DisplayName', sprintf('DBM, grid %s (%s ft)', runs(k).gridName, cell_text(runs(k))));
                w = [];
                if ~isempty(W); w = W(strcmp({W.name}, runs(k).gridName)); end
                if ~isempty(w)
                    [y, v] = wind_cut(w, Q{q, 1}, min(runs(k).dx, runs(k).dy));
                    plot(ax, y, shown(y, v), '--', 'Color', c, 'LineWidth', 1.6, ...
                         'DisplayName', sprintf('WIND, grid %s', w.name));
                end
            end
            xline(ax, yShock, 'k:', 'HandleVisibility', 'off');
            xlim(ax, [yWall yTop]);  xlabel(ax, sprintf('y (ft), up from the wedge surface at x = %.2g ft', xCut));
            if asError
                ylim(ax, [-2 2]);  ylabel(ax, [strtok(Q{q, 2}, ',') ': % from exact']);
            else
                ylabel(ax, Q{q, 2});
            end
            title(ax, strtok(Q{q, 2}, ','), 'FontWeight', 'bold');
        end
        legend(nexttile(tl, 1), 'Location', 'northeast');
        vs = '';  if ~isempty(W); vs = ' and NASA WIND'; end
        if asError
            title(tl, sprintf('%sDifference from exact along x = %.2g ft, DBM%s (grey: within 4 cells of the exact shock, where any captured shock is far off)', ...
                  label(sel), xCut, vs));
        else
            title(tl, sprintf('%sKT-D2V9 discrete Boltzmann vs exact%s, cut at x = %.2g ft (dotted: exact shock at y = %.3f ft)', ...
                  label(sel), vs, xCut, yShock));
        end
        finish(fig, name);

        function v = shown(y, v)
            % Error view: % from exact, blank inside the shock band.
            if ~asError; return; end
            v = 100*(v./exact(y) - 1);
            v(y > band(1) & y < band(2)) = NaN;
        end
    end

    function draw_check(k, name)
        % One run's check: Mach contours, approach to steady state, wall pressure against exact
        % and WIND (data/wall_<grid>.csv).
        d = runs(k);
        fig = figure('Color', 'w', 'Position', [60 60 1400 430], 'Visible', 'off');
        tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');

        ax = nexttile(tl);                      % Mach number field
        contourf(ax, d.X, d.Y, d.Mach, levels, 'LineColor', 'none');  hold(ax, 'on');
        plot(ax, [0 max(d.X(:))], [0 max(d.X(:))*tand(shockAngle)], 'w--');   % exact shock
        axis(ax, 'equal');  xlim(ax, [min(d.X(:)) max(d.X(:))]);  ylim(ax, [0 max(d.Y(:))]);
        colormap(ax, turbo);  clim(ax, [1.75 2.55]);  cb = colorbar(ax);  cb.Label.String = 'Mach';
        xlabel(ax, 'x (rotated frame)');  ylabel(ax, 'y');  title(ax, 'Mach number; dashed = exact shock');

        ax = nexttile(tl);                      % residual history
        semilogy(ax, d.hist(:,1), d.hist(:,2), 'k.-');  grid(ax, 'on');
        xlabel(ax, 't');  ylabel(ax, 'mean |\partial\rho/\partialt|');  title(ax, 'Approach to steady state');

        ax = nexttile(tl);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');   % wall pressure, in NASA's x
        xNasa = d.xc*cosd(wedge);
        plot(ax, [min(xNasa) 0 0 max(xNasa)], [1 1 ex.p21 ex.p21], 'k-', 'LineWidth', 2, 'DisplayName', 'Exact');
        names = struct('teno5','TENO5', 'teno5s','TENO5s', 'weno5js','WENO5-JS', 'weno5z','WENO5-Z');
        scheme = names.(regexprep(d.recon, 'c$', ''));   % trailing 'c': characteristic-wise
        plot(ax, xNasa, d.p(:,1), 'b.-', 'DisplayName', sprintf('KT-%s (\\Deltas = %.3g)', scheme, d.dx));
        wallFile = fullfile(here, 'data', ['wall_' d.gridName '.csv']);
        if opts.wind && isfile(wallFile)
            Wall = readmatrix(wallFile);        % columns: x, y, M, M_exact, p, p_exact
            plot(ax, Wall(:,1), Wall(:,5), 'r-', 'DisplayName', ['WIND ' d.gridName ' (same spacing)']);
        end
        xlabel(ax, 'x along NASA axis (ft)');  ylabel(ax, 'p/p_1 at the wall');
        title(ax, 'Wall pressure (first cell centre)');  legend(ax, 'Location', 'southeast');
        xlim(ax, [-0.2 1.0]);  ylim(ax, [0.8 3.1]);
        title(tl, sprintf('Grid %s (%s ft): run check', d.gridName, cell_text(d)));
        finish(fig, name);
    end

    function finish(fig, name)
        % Save the figure (drawn off screen, at its set size); then show it or close it.
        exportgraphics(fig, fullfile(outFolder, name), 'Resolution', 150);
        nSaved = nSaved + 1;
        if opts.show; show_on_screen(fig, name); else; close(fig); end
    end

    function s = label(sel)
        % Figure-title prefix naming the grid when a figure shows one run.
        s = '';
        if isscalar(sel); s = sprintf('Grid %s (%s ft): ', runs(sel).gridName, cell_text(runs(sel))); end
    end

    function s = cell_text(d)
        % Cell size: '0.01' for square cells, '0.0096 x 0.0085' (along x 'x' along y) for rectangular.
        if d.dx == d.dy; s = sprintf('%.3g', d.dx); else; s = sprintf('%.2g x %.2g', d.dx, d.dy); end
    end

    function [y, v] = cut(d, name)
        % Linear interpolation of the cell values along the cut, sampled every quarter cell.
        % Edges copy the nearest cell, so the profile reaches the wall (zero normal gradient
        % at the mirror wall).
        switch name
            case 'V';  F = hypot(d.ux, d.uy)/V1;
            otherwise; F = d.(name);
        end
        xe = [d.xc(1) - d.dx/2, d.xc(:)', d.xc(end) + d.dx/2];
        ye = [0, d.yc(:)', d.yc(end) + d.dy/2];
        G  = griddedInterpolant({xe, ye}, F([1 1:end end], [1 1:end end]), 'linear', 'none');
        y  = (yWall:min(d.dx, d.dy)/4:yTop)';
        Xr = xCut*cosd(wedge) + y*sind(wedge);  Yr = -xCut*sind(wedge) + y*cosd(wedge);   % NASA -> rotated
        v  = G(Xr, Yr);
    end

    function [y, v] = wind_cut(w, name, dx)
        % WIND's solution on the same cut, interpolated (linear) from its grid points.  Its
        % wall row repeats the first row above it, so near the wall the profile is flat.
        switch name
            case 'p';   F = w.pp1;
            case 'rho'; F = w.rho;
            case 'T';   F = w.Tt1;
            case 'V';   F = w.V/2.5;                 % WIND velocities are in units of a1; V1 = 2.5 a1
        end
        S = scatteredInterpolant(w.x(:), w.y(:), F(:), 'linear', 'none');
        y = (yWall:dx/4:yTop)';
        v = S(xCut + 0*y, y);
    end
end
