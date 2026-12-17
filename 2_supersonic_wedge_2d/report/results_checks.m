function results_checks()
% Extra numbers quoted in the Results section of the report that are not in convergence_L2.txt,
% summary.txt, the run logs or shock_thickness.txt.  Our solver (final_results/wedge_<G>.mat) and
% NASA WIND (data/wind_benchmark.mat) on grids A-D.  Read-only: changes no result.
%
% Error e = q/q_exact - 1 (%), the exact field, regions, cell areas and WIND point areas exactly as
% in convergence_L2.m (it reproduces its L2 values).  n = signed normal distance to the exact shock
% (+ ahead of it), y = distance from the wall (rotated frame).  Printed:
%  1. Plateau (x 0.4-0.95 ft, 20-80% of the shock height): L2 and worst cell to more digits, the
%     WIND/DBM ratios, mean and spread of e, the share of L2^2 in the bottom strip (20-35% of the
%     shock height), and the L2 over the core plateau (30-70% of the shock height).
%  2. No-shock region: area share ahead of the shock, and the share of L2^2 behind the shock
%     within 0.02 ft of the wall.
%  3. Wall layer, x 0.4-0.95 ft, behind the shock and outside the 0.05-ft shock band: mean e of
%     rho, T, p and entropy p/rho^gamma in the wall bin 0-0.005 ft; and, per grid line up from
%     the wall, the peak |e_rho| near the wall and the distance at which it falls to half (in ft
%     and in cells).
%  4. Entropy excess carried along the wall: integral of e_s dy across the layer (behind the
%     shock, below 60% of the shock height) at stations x, ours; WIND's entropy error at the wall
%     point at the same stations.
%  5. Whole-region L2 when the exact shock line is moved normal to itself by the offset that
%     minimises each code's own L2 (searched over +-0.6 h), and WIND's advantage before and after.
% Output: printed and saved as results_checks.txt next to this file.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
B = load(fullfile(root, 'data', 'wind_benchmark.mat'), 'W');
fid = fopen(fullfile(here, 'results_checks.txt'), 'w');
G = 'ABCD';  gam = 1.4;  wd = 15;  qn = {'p', 'rho', 'T', '|V|'};  code = {'DBM', 'WIND'};
ex = load(fullfile(root, 'final_results', 'wedge_A.mat'), 'ex');  ex = ex.ex;
sa = ex.beta - wd;                              % exact shock angle above the wall
V1 = 2.5*sqrt(gam);  V2 = ex.M2*sqrt(gam*ex.T21);
ex2 = [ex.p21, ex.r21, ex.T21, V2/sqrt(gam)];  ex1 = [1, 1, 1, V1/sqrt(gam)];
s2 = ex.p21/ex.r21^gam;                         % exact entropy p/rho^gamma behind the shock

S = cell(2, 4);                                 % S{code, grid}: X, Y (rotated), q, dA, lines along dim 1
for g = 1:4
    d = load(fullfile(root, 'final_results', ['wedge_' G(g) '.mat']), 'p', 'rho', 'T', 'ux', 'uy', 'X', 'Y', 'dx', 'dy');
    S{1, g} = lines_dim1(struct('X', d.X, 'Y', d.Y, 'dA', d.dx*d.dy*ones(size(d.X)), ...
                                'q', {{d.p, d.rho, d.T, hypot(d.ux, d.uy)/sqrt(gam)}}));
    w = B.W(g);  xr = w.x*cosd(wd) + w.y*sind(wd);  yr = -w.x*sind(wd) + w.y*cosd(wd);
    S{2, g} = lines_dim1(struct('X', xr, 'Y', yr, 'dA', node_areas(w.x, w.y), 'q', {{w.pp1, w.rho, w.Tt1, w.V}}));
end

%% 1. Plateau
out('1. PLATEAU (x 0.4-0.95 ft, 20-80%% of the shock height), %% of exact\n');
for g = 1:4
    for c = 1:2
        s = S{c, g};  E = errs(s, 0);  fr = s.Y./(s.X*tand(sa));
        pl = s.X > 0.4 & s.X < 0.95 & fr > 0.2 & fr < 0.8;  core = s.X > 0.4 & s.X < 0.95 & fr > 0.3 & fr < 0.7;
        L = cellfun(@(e) l2(e, s.dA, pl), E);  Lc = cellfun(@(e) l2(e, s.dA, core), E);
        Wc = cellfun(@(e) 100*max(abs(e(pl))), E);
        low = cellfun(@(e) 100*sum(e(pl & fr < 0.35).^2.*s.dA(pl & fr < 0.35))/sum(e(pl).^2.*s.dA(pl)), E);
        mn = cellfun(@(e) 100*mean(e(pl)), E);  sd = cellfun(@(e) 100*std(e(pl)), E);
        R(c, g) = struct('L', L, 'Lc', Lc, 'W', Wc);  %#ok<AGROW>
        out('%s %-4s L2 %s | worst %s | core 30-70%% L2 %s\n', G(g), code{c}, f4(L, '%.5f'), f4(Wc, '%.4f'), f4(Lc, '%.4f'));
        out('         mean e %s | std e %s | share of L2^2 in 20-35%% strip %s\n', f4(mn, '%+.5f'), f4(sd, '%.5f'), f4(low, '%.1f'));
    end
    out('%s WIND/DBM: L2 %s | worst %s | core %s\n', G(g), f4(R(2, g).L./R(1, g).L, '%.1f'), ...
        f4(R(2, g).W./R(1, g).W, '%.1f'), f4(R(2, g).Lc./R(1, g).Lc, '%.1f'));
end
out('(columns p, rho, T, |V|)\n');

%% 2. No-shock region
out('\n2. NO-SHOCK REGION (whole region less |n| <= 0.05 ft), grid D\n');
for c = 1:2
    s = S{c, 4};  E = errs(s, 0);  n = ndist(s, 0);
    whole = s.X >= 0 & s.X <= 0.95 & s.Y >= 0 & s.Y <= 0.55;  ns = whole & abs(n) > 0.05;
    wall = ns & n < 0 & s.Y < 0.02;
    sh = cellfun(@(e) 100*sum(e(wall).^2.*s.dA(wall))/sum(e(ns).^2.*s.dA(ns)), E);
    out('%-4s area ahead of the shock %.1f%% (error 0) | share of L2^2 behind the shock within 0.02 ft of the wall: %s (p, rho, T, |V|)\n', ...
        code{c}, 100*sum(s.dA(ns & n > 0))/sum(s.dA(ns)), f4(sh, '%.1f'));
end

%% 3. Wall layer
out('\n3. WALL LAYER, x 0.4-0.95 ft, behind the shock, outside the band\n');
for c = 1:2
    s = S{c, 4};  E = errs(s, 0);  n = ndist(s, 0);
    es = 100*((s.q{1}./s.q{2}.^gam)/s2 - 1);
    bin = s.X > 0.4 & s.X < 0.95 & n < -0.05 & s.Y >= 0 & s.Y < 0.005;
    out('D %-4s mean e in the wall bin 0-0.005 ft: rho %+.4f%%  T %+.4f%%  p %+.4f%%  entropy %+.4f%%\n', ...
        code{c}, 100*mean(E{2}(bin)), 100*mean(E{3}(bin)), 100*mean(E{1}(bin)), mean(es(bin)));
end
out('Per grid line up from the wall: peak |e_rho| near the wall, and the distance at which it falls to half\n');
for g = 1:4
    for c = 1:2
        s = S{c, g};  E = errs(s, 0);  n = ndist(s, 0);  pk = [];  hw = [];  sp = [];
        for j = 1:size(s.X, 2)
            if mean(s.X(:, j)) < 0.4 || mean(s.X(:, j)) > 0.95; continue; end
            [yy, o] = sort(s.Y(:, j));  ee = abs(E{2}(o, j));  m = n(o, j) < -0.05 & yy >= 0;  yy = yy(m);  ee = ee(m);
            [pv, ip] = max(ee(yy < 0.1));  k = find(ee(ip:end) < pv/2, 1);  if isempty(k); continue; end
            pk(end+1) = pv;  hw(end+1) = yy(ip+k-1);  sp(end+1) = median(diff(yy(1:min(10, end))));   %#ok<AGROW>
        end
        out('%s %-4s peak |e_rho| %.3f%%   half-width %.4f ft = %.2f cells\n', G(g), code{c}, 100*mean(pk), mean(hw), mean(hw./sp));
    end
end

%% 4. Entropy excess along the wall
xq = [0.05 0.1 0.2 0.3 0.4 0.6 0.8 0.95];
out('\n4. ENTROPY ALONG THE WALL at x = %s ft\n', mat2str(xq));
out('DBM: integral of e_s dy across the layer (below 60%% of the shock height), 1e-5 ft\n');
for g = 1:4
    s = S{1, g};  es = (s.q{1}./s.q{2}.^gam)/s2 - 1;  v = zeros(size(xq));
    for k = 1:numel(xq)
        [~, j] = min(abs(s.X(1, :) - xq(k)));  m = s.Y(:, j) < 0.6*s.X(1, j)*tand(sa);
        v(k) = 1e5*sum(es(m, j))*(s.Y(2, j) - s.Y(1, j));
    end
    out('  %s %s\n', G(g), sprintf('%8.2f', v));
end
s = S{2, 4};  es = 100*((s.q{1}./s.q{2}.^gam)/s2 - 1);
out('WIND, grid D: entropy error at the wall point, %%: %s\n', sprintf('%+8.3f', interp1(s.X(1, :), es(1, :), xq)));

%% 5. Shock offset
out('\n5. WHOLE-REGION L2 (%%) with the exact shock line moved by the offset delta that minimises it\n');
for g = 1:4
    Lb = zeros(2, 4);  L0 = Lb;
    for c = 1:2
        s = S{c, g};  whole = s.X >= 0 & s.X <= 0.95 & s.Y >= 0 & s.Y <= 0.55;
        h = sqrt(mean(s.dA(whole)));  dl = linspace(-0.6*h, 0.6*h, 241);  row = '';
        for k = 1:4
            Lv = arrayfun(@(del) l2(errk(s, del, k), s.dA, whole), dl);  [Lb(c, k), io] = min(Lv);
            L0(c, k) = l2(errk(s, 0, k), s.dA, whole);
            row = [row sprintf('  %s %.4f -> %.4f (delta %+.2f cells)', qn{k}, L0(c, k), Lb(c, k), dl(io)/h)];   %#ok<AGROW>
        end
        out('%s %-4s%s\n', G(g), code{c}, row);
    end
    out('%s WIND lower than DBM by (%%): as measured %s | each at its best offset %s\n', G(g), ...
        f4(100*(1 - L0(2, :)./L0(1, :)), '%.1f'), f4(100*(1 - Lb(2, :)./Lb(1, :)), '%.1f'));
end
fclose(fid);

    function out(varargin)
        fprintf(varargin{:});  fprintf(fid, varargin{:});
    end
    function n = ndist(s, del)
        n = s.Y*cosd(sa) - s.X*sind(sa) - del;
    end
    function E = errs(s, del)
        E = arrayfun(@(k) errk(s, del, k), 1:4, 'UniformOutput', false);
    end
    function e = errk(s, del, k)
        behind = s.X > 0 & ndist(s, del) < 0;
        e = s.q{k}./(ex1(k) + (ex2(k) - ex1(k))*behind) - 1;
    end
end

function v = l2(e, dA, m)
v = 100*sqrt(sum(e(m).^2.*dA(m))/sum(dA(m)));
end

function t = f4(v, fmt)
t = strjoin(arrayfun(@(z) sprintf(fmt, z), v, 'UniformOutput', false), ' ');
end

function s = lines_dim1(s)
% Arrange the arrays so that grid lines up from the wall run along dim 1 (row 1 at the wall).
if mean(abs(diff(s.Y, 1, 1)), 'all') < mean(abs(diff(s.Y, 1, 2)), 'all')
    s.X = s.X.';  s.Y = s.Y.';  s.dA = s.dA.';  s.q = cellfun(@(z) z.', s.q, 'UniformOutput', false);
end
end

function a = node_areas(x, y)
% as in convergence_L2.m (NASA's wedgerr.f, subroutine AREAS)
hi = @(z) 0.5*[z(2,:) - z(1,:); z(3:end,:) - z(1:end-2,:); z(end,:) - z(end-1,:)];
hj = @(z) 0.5*[z(:,2) - z(:,1), z(:,3:end) - z(:,1:end-2), z(:,end) - z(:,end-1)];
a = abs(hi(x).*hj(y) - hj(x).*hi(y));
end
