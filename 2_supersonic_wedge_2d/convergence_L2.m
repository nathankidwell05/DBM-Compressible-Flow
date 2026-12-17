function [L2, L1, dxs] = convergence_L2(files, tableFolder, figureFolder, opts)
% L2 grid-convergence study of D2V9_Wedge_Solver.m against the exact oblique-shock solution, with
% NASA's WIND (data/wind_benchmark.mat, grids A-D) over the same regions.
%
% Error of a quantity q at a point: e = q/q_exact - 1.  Over a region,
%   L2 = sqrt( sum(e^2 dA) / sum(dA) )      (also L1 = sum(|e| dA) / sum(dA), for reference)
% with dA the cell area (ours, uniform) or the area around each grid point (WIND, as NASA's
% wedgerr.f).  The exact value is taken at the cell centre or grid point.  Regions, in the
% rotated frame (wedge face along x), the same physical region on every grid:
%   whole      x 0-0.95 ft, y 0-0.55 ft: freestream, shock, the flow behind it, the wall
%   no shock   the same, less the band within 0.05 ft (normal distance) of the exact shock
%   plateau    x 0.4-0.95 ft, 20-80% of the shock height: away from the shock, wall and tip
% Cell size h = sqrt(mean cell area) over the whole region, for both codes: sqrt(dx*dy) for our
% uniform (square or rectangular) cells, sqrt(mean of the areas around WIND's grid points) for
% WIND (dxs, one row per solver).  Observed order between consecutive grids, from each code's own
% sizes:  p = log(L2(h1)/L2(h2)) / log(h1/h2).
% A captured shock is O(1) wrong across a band O(h) wide, so while the shock is in the region
% L2 can fall at most like h^(1/2), and L1 like h, whatever the scheme's formal order.
%
% Output: convergence_L2.txt in tableFolder (opts.table) and convergence_L2.png in figureFolder
% (opts.figure); opts.wind includes WIND, opts.show also opens the figure on screen.
%   convergence_L2                                       % every saved run in results/
%   convergence_L2({fileA, fileB, ...}, tableFolder, figureFolder, struct('wind', false))
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(files)
    files = arrayfun(@(g) fullfile(here, 'results', ['wedge_' g '.mat']), 'ABCD', 'UniformOutput', false);
    files = files(isfile(files));
end
if nargin < 2 || isempty(tableFolder); tableFolder = fullfile(here, 'results'); end
if nargin < 3 || isempty(figureFolder); figureFolder = fullfile(here, 'figures'); end
if nargin < 4; opts = struct(); end
defaults = struct('table', true, 'figure', true, 'wind', true, 'show', false);
for name = fieldnames(defaults)'
    if ~isfield(opts, name{1}); opts.(name{1}) = defaults.(name{1}); end
end
assert(numel(files) > 1, 'Grid convergence needs two or more grids');

gamma = 1.4;  wedge = 15;
windFile = fullfile(here, 'data', 'wind_benchmark.mat');
withWind = opts.wind && isfile(windFile);
if opts.wind && ~withWind; warning('No %s: study made without WIND', windFile); end
ex = load(files{1}, 'ex');  ex = ex.ex;         % exact solution, as the solver computed it
sa = ex.beta - wedge;                           % exact shock angle above the wall
V2 = ex.M2*sqrt(gamma*ex.T21);  V1 = 2.5*sqrt(gamma);   % speeds in solver units (a1 = sqrt(gamma))
names   = {'p', 'rho', 'T', '|V|'};
longNames = {'Pressure', 'Density', 'Temperature', 'Velocity'};
regions = {'whole', 'no shock', 'plateau'};

% Errors of every solution: L2(solver, grid, region, quantity), and L1 alike
grids = 'ABCD';
dxs = nan(2, 4);                                % cell size h (ft): row 1 ours, row 2 WIND
L2 = nan(2, 4, 3, 4);  L1 = L2;
for k = 1:numel(files)                          % ours: cell centres, equal areas
    d = load(files{k}, 'p', 'rho', 'T', 'ux', 'uy', 'X', 'Y', 'dx', 'gridName');
    dy = cell_height(files{k}, d.dx);
    g = find(grids == d.gridName);
    dxs(1, g) = sqrt(d.dx*dy);
    q = {d.p, d.rho, d.T, hypot(d.ux, d.uy)/a1()};
    [L2(1, g, :, :), L1(1, g, :, :)] = norms(d.X, d.Y, q, ones(size(d.X)));
end
for g = 1:4*withWind                            % WIND: grid points, areas as in wedgerr.f
    if g == 1; B = load(windFile, 'W'); end
    w = B.W(g);
    xr = w.x*cosd(wedge) + w.y*sind(wedge);  yr = -w.x*sind(wedge) + w.y*cosd(wedge);
    q = {w.pp1, w.rho, w.Tt1, w.V};             % WIND speeds are already in units of a1
    dA = node_areas(w.x, w.y);
    [L2(2, g, :, :), L1(2, g, :, :)] = norms(xr, yr, q, dA);
    inWhole = xr >= 0 & xr <= 0.95 & yr >= 0 & yr <= 0.55;    % the whole region
    dxs(2, g) = sqrt(mean(dA(inWhole)));
end

solver = {'DBM', 'WIND'};  nSolver = 1 + withWind;
if opts.table                                   % table
    if ~isfolder(tableFolder); mkdir(tableFolder); end
    fid = fopen(fullfile(tableFolder, 'convergence_L2.txt'), 'w');
    out('L2 error against the exact solution (%% of exact), and observed order p = log(L2(h1)/L2(h2))/log(h1/h2)\n');
    out('Cell size h = sqrt(mean cell area) over the whole region (ft):\n');
    out('  KT-D2V9 discrete Boltzmann (DBM), grids A-D: %s\n', sprintf('%-9.5f', dxs(1, :)));
    if withWind; out('  NASA WIND, grids A-D:                        %s\n', sprintf('%-9.5f', dxs(2, :))); end
    for r = 1:3
        out('\n%s\n  %-4s %-5s %9s %9s %9s %9s   %6s %6s %6s\n', upper(regions{r}), 'q', '', 'A', 'B', 'C', 'D', 'A-B', 'B-C', 'C-D');
        for n = 1:4
            for s = 1:nSolver
                e = squeeze(L2(s, :, r, n));  p = order(e, dxs(s, :));
                out('  %-4s %-5s %s   %s\n', names{n}, solver{s}, sprintf('%9.4f', 100*e), sprintf('%6.2f', p));
            end
        end
    end
    out('\nL1, whole region, for reference (a captured shock limits it to order 1)\n');
    for n = 1:4
        for s = 1:nSolver
            e = squeeze(L1(s, :, 1, n));  p = order(e, dxs(s, :));
            out('  %-4s %-5s %s   %s\n', names{n}, solver{s}, sprintf('%9.4f', 100*e), sprintf('%6.2f', p));
        end
    end
    fclose(fid);
    fprintf('Saved convergence_L2.txt in %s\n', tableFolder);
end

if opts.figure                                  % figure: one panel per quantity; colour = region,
                                                %   solid = DBM, dashed = WIND
    regCol = [0.384 0.314 0.839; 0.890 0.286 0.282; 0.788 0.522 0.000];
    fig = figure('Color', 'w', 'Position', [60 60 1300 900], 'Visible', 'off');
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for n = 1:4
        ax = nexttile(tl);  hold(ax, 'on');  box(ax, 'on');  grid(ax, 'on');
        set(ax, 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse');
        for r = 1:3
            for s = 1:nSolver
                e = 100*squeeze(L2(s, :, r, n));  ok = ~isnan(e);
                style = {'-o', '--s'};
                plot(ax, dxs(s, ok), e(ok), style{s}, 'Color', regCol(r, :), 'LineWidth', 1.6, ...
                     'MarkerFaceColor', regCol(r, :)*(s == 1) + [1 1 1]*(s == 2), 'MarkerSize', 6, ...
                     'DisplayName', sprintf('%s, %s', solver{s}, regions{r}));
            end
        end
        % reference slopes, drawn from the coarsest DBM 'whole' and 'plateau' points to the finest DBM grid
        gEnd = find(~isnan(L2(1, :, 1, n)), 1, 'last');
        for r = [1 3]
            e0 = 100*L2(1, 1, r, n);  slope = 1/2 + (r == 3)/2;  h = dxs(1, :);
            plot(ax, h([1 gEnd]), e0*(h([1 gEnd])/h(1)).^slope, ':', 'Color', [0.45 0.45 0.45], ...
                 'LineWidth', 1.2, 'HandleVisibility', 'off');
            text(ax, h(gEnd), e0*(h(gEnd)/h(1))^slope, sprintf('  slope %g', slope), ...
                 'Color', [0.35 0.35 0.35], 'FontSize', 10, 'VerticalAlignment', 'top');
        end
        hs = fliplr(dxs(1, ~isnan(dxs(1, :))));  xticks(ax, hs);  xticklabels(ax, arrayfun(@(h) sprintf('%.4g', h), hs, 'UniformOutput', false));
        xlim(ax, [min(dxs(:))*0.85 max(dxs(:))*1.15]);
        xlabel(ax, 'cell size h = sqrt(cell area), ft (ticks: DBM grids)');  ylabel(ax, 'L2 error (% of exact)');
        title(ax, longNames{n}, 'FontWeight', 'bold');
    end
    legend(nexttile(tl, 1), 'Location', 'southwest', 'NumColumns', 2);
    title(tl, ['L2 grid convergence against the exact solution: KT-D2V9 discrete Boltzmann (solid)' ...
               repmat(' and NASA WIND (dashed)', 1, withWind)]);
    if ~isfolder(figureFolder); mkdir(figureFolder); end
    exportgraphics(fig, fullfile(figureFolder, 'convergence_L2.png'), 'Resolution', 150);
    fprintf('Saved convergence_L2.png in %s\n', figureFolder);
    if opts.show; show_on_screen(fig, 'convergence_L2.png'); else; close(fig); end
end

    function out(varargin)
        fprintf(varargin{:});  fprintf(fid, varargin{:});   % to the screen and the table file
    end

    function p = order(e, h)
        p = log(e(1:3)./e(2:4))./log(h(1:3)./h(2:4));   % observed order between consecutive grids
    end

    function a = a1()
        a = sqrt(gamma);                        % freestream sound speed, solver units
    end

    function [l2, l1] = norms(X, Y, q, dA)
        % L2 and L1 of e = q/q_exact - 1 over each region, for each quantity (1 x 1 x 3 x 4).
        behind = X > 0 & Y < X*tand(sa);        % below the exact shock: post-shock state
        exact  = {1 + (ex.p21 - 1)*behind, 1 + (ex.r21 - 1)*behind, 1 + (ex.T21 - 1)*behind, ...
                  (V1 + (V2 - V1)*behind)/a1()};
        whole  = X >= 0 & X <= 0.95 & Y >= 0 & Y <= 0.55;
        nDist  = Y*cosd(sa) - X*sind(sa);       % signed normal distance to the shock line
        in = {whole, whole & abs(nDist) > 0.05, X > 0.4 & X < 0.95 & Y > 0.2*X*tand(sa) & Y < 0.8*X*tand(sa)};
        l2 = nan(1, 1, 3, 4);  l1 = l2;
        for rr = 1:3
            for nn = 1:4
                e = q{nn}(in{rr})./exact{nn}(in{rr}) - 1;  wgt = dA(in{rr});
                l2(1, 1, rr, nn) = sqrt(sum(e.^2.*wgt)/sum(wgt));
                l1(1, 1, rr, nn) = sum(abs(e).*wgt)/sum(wgt);
            end
        end
    end
end

function a = node_areas(x, y)
% Area of the cell around each grid point, as in NASA's wedgerr.f (subroutine AREAS): half the
% differences to the neighbours along i and j (one-sided at the boundaries), then their cross
% product.
    hi = @(z) 0.5*[z(2,:) - z(1,:); z(3:end,:) - z(1:end-2,:); z(end,:) - z(end-1,:)];
    hj = @(z) 0.5*[z(:,2) - z(:,1), z(:,3:end) - z(:,1:end-2), z(:,end) - z(:,end-1)];
    a = abs(hi(x).*hj(y) - hj(x).*hi(y));
end
