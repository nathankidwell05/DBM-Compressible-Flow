function wedge_summary(files, outFolder, withWind)
% Results table for saved runs of D2V9_Wedge_Solver.m, one row per grid: the shock angle, and the
% worst cell behind the shock for pressure, density, temperature and velocity, as % from exact,
% beside NASA's WIND on the same grid (data/wind_benchmark.mat) when withWind.  "Behind the
% shock" is the plateau of the L2 study: x 0.4-0.95 ft along the wedge, 20-80% of the shock
% height, away from the shock, the wall and the tip.  Last column: the shock's thickness, the
% 10-90% rise of the pressure along NASA's cut at x = 0.8 ft, in ft (WIND alike).  Printed, and
% saved as summary.txt.
%   wedge_summary({'results/wedge_A.mat', 'results/wedge_B.mat'}, 'results', true)
here = fileparts(mfilename('fullpath'));
if nargin < 2 || isempty(outFolder); outFolder = fullfile(here, 'results'); end
if nargin < 3; withWind = true; end
windFile = fullfile(here, 'data', 'wind_benchmark.mat');
if withWind && ~isfile(windFile); warning('No %s: table made without WIND', windFile); withWind = false; end
if withWind; B = load(windFile, 'W'); end
if ~isfolder(outFolder); mkdir(outFolder); end

gamma = 1.4;  wedge = 15;  xCut = 0.8;           % xCut: NASA's cut, where the shock thickness is measured
fid = fopen(fullfile(outFolder, 'summary.txt'), 'w');
ex = load(files{1}, 'ex');  ex = ex.ex;
sa = ex.beta - wedge;                           % exact shock angle above the wall
exact = [ex.p21, ex.r21, ex.T21, ex.M2*sqrt(ex.T21)];   % p, rho, T, |V| in units of a1
out('RESULTS AGAINST THE EXACT SOLUTION\n');
out('Worst cell behind the shock (x 0.4-0.95 ft along the wedge, 20-80%% of the shock height), %% from exact\n\n');
head = {'Pressure', 'Density', 'Temperature', 'Velocity'};
out('  %-4s  %-17s  %-14s', 'Grid', 'Cell dx x dy (ft)', 'Shock angle');
out('  %-14s', head{:}, 'Shock (ft)');
out('\n  %-4s  %-17s  %-14s', '', '', sprintf('(exact %.3f)', ex.beta));
sub = 'DBM';  if withWind; sub = sprintf('%-7s%-7s', 'DBM', 'WIND'); end
out('  %-14s', sub, sub, sub, sub, sub);
out('\n');
for k = 1:numel(files)
    d = load(files{k}, 'p', 'rho', 'T', 'ux', 'uy', 'X', 'Y', 'xc', 'yc', 'dx', 'gridName', 'measuredAngle');
    dy = cell_height(files{k}, d.dx);
    ours = worst(d.X, d.Y, {d.p, d.rho, d.T, hypot(d.ux, d.uy)/sqrt(gamma)});
    wind = nan(1, 4);
    yCut = xCut*tand(ex.beta) + (-0.06:min(d.dx, dy)/20:0.06)';   % NASA y, across the exact shock
    G = griddedInterpolant({d.xc(:), d.yc(:)}, d.p, 'linear', 'none');
    ours(5) = thickness(yCut, G(xCut*cosd(wedge) + yCut*sind(wedge), -xCut*sind(wedge) + yCut*cosd(wedge)));
    if withWind
        w = B.W(strcmp({B.W.name}, d.gridName));
        xr = w.x*cosd(wedge) + w.y*sind(wedge);  yr = -w.x*sind(wedge) + w.y*cosd(wedge);
        wind = worst(xr, yr, {w.pp1, w.rho, w.Tt1, w.V});
        S = scatteredInterpolant(w.x(:), w.y(:), w.pp1(:), 'linear', 'none');
        wind(5) = thickness(yCut, S(xCut + 0*yCut, yCut));
    end
    out('  %-4s  %-17s  %-14.3f', d.gridName, sprintf('%.5f x %.5f', d.dx, dy), d.measuredAngle + wedge);
    for n = 1:4
        if withWind
            out('  %-7.3f%-7.3f', ours(n), wind(n));
        else
            out('  %-14.3f', ours(n));
        end
    end
    if withWind; out('  %-7.4f%-7.4f', ours(5), wind(5)); else; out('  %-14.4f', ours(5)); end
    out('\n');
end
out('\nShock (ft): 10-90%% rise of the pressure across the shock along NASA''s cut at x = %.1f ft\n', xCut);
fclose(fid);
fprintf('Saved summary.txt in %s\n', outFolder);

    function e = worst(X, Y, q)
        % Largest |q/q_exact - 1| in %, over the plateau, for each quantity.
        in = X > 0.4 & X < 0.95 & Y > 0.2*X*tand(sa) & Y < 0.8*X*tand(sa);
        e = cellfun(@(v, x) 100*max(abs(v(in)/x - 1)), q, num2cell(exact));
    end

    function w = thickness(y, p)
        % Distance over which the pressure rises from 10% to 90% of its jump (ft).
        f = (p - 1)/(ex.p21 - 1);               % 1 behind the shock (low y), 0 ahead of it
        w = y(find(f > 0.1, 1, 'last')) - y(find(f > 0.9, 1, 'last'));
    end

    function out(varargin)
        fprintf(varargin{:});  fprintf(fid, varargin{:});   % to the screen and the table file
    end
end
