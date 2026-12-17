%% Report figure: NASA's WIND grid A in NASA's frame, the same grid rotated 15 deg, and our matched grid A
%  Output: report/figures/grid_comparison.png.  WIND's points are read from NASA's grid
%  (data/wind_benchmark.mat) and rotated 15 deg; our grid follows the matching rule of the
%  report: dx = WIND's median spacing along the wall, dy = its median spacing normal to the
%  wall, tip on a cell face.  dxA and dyA are those of the final grid A run.

here = fileparts(mfilename('fullpath'));
B = load(fullfile(here, '..', 'data', 'wind_benchmark.mat'), 'W');
w = B.W(strcmp({B.W.name}, 'A'));
xr =  w.x*cosd(15) + w.y*sind(15);              % NASA frame -> rotated frame
yr = -w.x*sind(15) + w.y*cosd(15);

dxA = 0.019181;  dyA = 0.016949;                % grid A of the final runs (final_results/log_A.txt)
nUp = ceil(0.2/dxA);  xMin = -nUp*dxA;          % tip on a cell face
Nx = round((1.0 - xMin)/dxA);  Ny = round(0.6/dyA);
xf = xMin + (0:Nx)*dxA;  yf = (0:Ny)*dyA;       % our cell faces

fs = 11;  lims = {[-0.22 1.0], [0 0.6]};
fig = figure('Color', 'w', 'Position', [60 60 1100 1900], 'Visible', 'off', 'PaperPositionMode', 'auto');
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl);  hold(ax, 'on');               % NASA's own frame, as in NASA's file
fill(ax, [0 1 1], [0 0 tand(15)], [0.85 0.85 0.85], 'EdgeColor', 'none');
plot(ax, w.x, w.y, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6);
plot(ax, w.x', w.y', '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6);
plot(ax, [0 1], [0 tand(15)], 'k-', 'LineWidth', 2.5);
plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
axis(ax, 'equal');  xlim(ax, [-0.5 1.0]);  ylim(ax, [0 1.0]);  box(ax, 'on');
set(ax, 'FontSize', 11, 'Layer', 'top');  xlabel(ax, 'x (ft)');  ylabel(ax, 'y (ft)');
title(ax, sprintf('(a) NASA''s WIND grid A (%d x %d points) in NASA''s frame', size(w.x, 1), size(w.x, 2)), ...
      'FontWeight', 'normal', 'FontSize', 12);

ax = nexttile(tl);  hold(ax, 'on');
plot(ax, xr, yr, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6);      % lines of constant j
plot(ax, xr', yr', '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6);    % lines of constant i
finish(ax, sprintf('(b) The same grid rotated 15%s into our frame (region of our grid)', char(176)));

ax = nexttile(tl);  hold(ax, 'on');
for x = xf; plot(ax, [x x], yf([1 end]), '-', 'Color', [0.10 0.30 0.70], 'LineWidth', 0.6); end
for y = yf; plot(ax, xf([1 end]), [y y], '-', 'Color', [0.10 0.30 0.70], 'LineWidth', 0.6); end
finish(ax, sprintf('(c) Our grid A: %d x %d cells, %s = %.6f ft, %s = %.6f ft', Nx, Ny, ...
       '\Deltax', dxA, '\Deltay', dyA));

outDir = fullfile(here, 'figures');
if ~isfolder(outDir); mkdir(outDir); end
print(fig, fullfile(outDir, 'grid_comparison.png'), '-dpng', '-r300');
close(fig);
fprintf('Saved %s\n', fullfile(outDir, 'grid_comparison.png'));

function finish(ax, ttl)
    lims = {[-0.22 1.0], [0 0.6]};
    plot(ax, [0 1], [0 0], 'k-', 'LineWidth', 2.5);                       % wedge face
    plot(ax, 0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);       % tip
    axis(ax, 'equal');  xlim(ax, lims{1});  ylim(ax, lims{2});  box(ax, 'on');
    set(ax, 'FontSize', 11, 'Layer', 'top');
    xlabel(ax, 'x (ft), along the wedge face');  ylabel(ax, 'y (ft)');
    title(ax, ttl, 'FontWeight', 'normal', 'FontSize', 12);
end
