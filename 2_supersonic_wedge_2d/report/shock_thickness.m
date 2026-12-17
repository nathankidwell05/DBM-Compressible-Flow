function shock_thickness()
% Shock thickness of our solver (final_results/wedge_<G>.mat) and NASA WIND (data/wind_benchmark.mat)
% on grids A-D, for the Results section of the report.  Read-only: changes no result.
%
% Along every grid line that runs up from the wall (our cell columns; WIND's j-lines), with
% x between 0.4 and 0.95 ft along the wedge, the normal distance to the exact shock is
%   n = y cos(sigma) - x sin(sigma),   sigma = beta - 15 deg (shock angle above the wall).
% On each line we find where the normalised pressure P = (p - 1)/(p2/p1 - 1) crosses 0.1 and 0.9
% (the crossings nearest the exact shock, linear interpolation) and call their distance apart the
% 10-90% shock width, in ft.  Dividing by the mean step in n between neighbouring points on that
% line across the shock gives the width in cells.  Density is treated the same way.
% Also printed: the share of the whole-region L2^2 pressure error (convergence_L2.m) that lies
% within 0.05 ft (normal distance) of the exact shock.
% Output: printed and saved as shock_thickness.txt next to this file.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
B = load(fullfile(root, 'data', 'wind_benchmark.mat'), 'W');
fid = fopen(fullfile(here, 'shock_thickness.txt'), 'w');
out('Shock thickness, 10-90%% rise normal to the exact shock, mean over x = 0.4-0.95 ft along the wedge\n');
out('%-4s %-5s %12s %14s %10s %10s %14s\n', 'Grid', 'Code', 'width p (ft)', 'spacing (ft)', 'cells, p', 'cells, rho', 'band share %');
for g = 1:4
    G = 'ABCD';  G = G(g);
    d = load(fullfile(root, 'final_results', ['wedge_' G '.mat']), 'p', 'rho', 'X', 'Y', 'ex');
    ex = d.ex;  sa = ex.beta - 15;
    r = measure(d.X, d.Y, d.p, d.rho, ones(size(d.X)), ex, sa);
    out('%-4s %-5s %12.5f %14.5f %10.2f %10.2f %14.2f\n', G, 'DBM', r);
    w = B.W(g);  xr = w.x*cosd(15) + w.y*sind(15);  yr = -w.x*sind(15) + w.y*cosd(15);
    r = measure(xr, yr, w.pp1, w.rho, node_areas(w.x, w.y), ex, sa);
    out('%-4s %-5s %12.5f %14.5f %10.2f %10.2f %14.2f\n', G, 'WIND', r);
end
fclose(fid);
    function out(varargin)
        fprintf(varargin{:});  fprintf(fid, varargin{:});
    end
end

function r = measure(X, Y, p, rho, dA, ex, sa)
nD = Y*cosd(sa) - X*sind(sa);
if mean(abs(diff(Y, 1, 1)), 'all') < mean(abs(diff(Y, 1, 2)), 'all')   % lines up from the wall along dim 1
    X = X.';  Y = Y.';  p = p.';  rho = rho.';  nD = nD.';  dA = dA.';
end
P = (p - 1)/(ex.p21 - 1);  R = (rho - 1)/(ex.r21 - 1);
W = [];  WR = [];  Sp = [];
for j = 1:size(X, 2)
    xm = mean(X(:, j));  if xm < 0.4 || xm > 0.95; continue; end
    [n, o] = sort(nD(:, j));  q = P(o, j);  s = R(o, j);
    a = cross(n, q, 0.1);  b = cross(n, q, 0.9);  ar = cross(n, s, 0.1);  br = cross(n, s, 0.9);
    if any(isnan([a b ar br])); continue; end
    in = n > b - 0.01 & n < a + 0.01;
    W(end+1) = a - b;  WR(end+1) = ar - br;  Sp(end+1) = mean(diff(n(in)));   %#ok<AGROW>
end
behind = X > 0 & Y < X*tand(sa);  e = p./(1 + (ex.p21 - 1)*behind) - 1;
whole = X >= 0 & X <= 0.95 & Y >= 0 & Y <= 0.55;  band = whole & abs(nD) <= 0.05;
share = 100*sum(e(band).^2.*dA(band))/sum(e(whole).^2.*dA(whole));
r = [mean(W), mean(Sp), mean(W./Sp), mean(WR./Sp), share];
end

function z = cross(n, q, L)
k = find((q(1:end-1) - L).*(q(2:end) - L) <= 0 & abs(n(1:end-1)) < 0.1);
if isempty(k); z = NaN; return; end
[~, i] = min(abs(n(k)));  k = k(i);
z = n(k) + (L - q(k))*(n(k+1) - n(k))/(q(k+1) - q(k));
end

function a = node_areas(x, y)
% as in convergence_L2.m (NASA's wedgerr.f, subroutine AREAS)
hi = @(z) 0.5*[z(2,:) - z(1,:); z(3:end,:) - z(1:end-2,:); z(end,:) - z(end-1,:)];
hj = @(z) 0.5*[z(:,2) - z(:,1), z(:,3:end) - z(:,1:end-2), z(:,end) - z(:,end-1)];
a = abs(hi(x).*hj(y) - hj(x).*hi(y));
end
