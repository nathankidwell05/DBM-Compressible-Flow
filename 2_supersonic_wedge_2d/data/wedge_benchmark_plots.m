%% ========================================================================
%  MACH 2.5 FLOW OVER A 15-DEGREE WEDGE -- THE TWO BENCHMARK SOLUTIONS
%  ========================================================================
%  Plots the two references for the wedge case side by side (Mach number,
%  pressure, density, temperature, velocity), and saves wind_benchmark.mat
%  for the scripts in the folder above:
%
%    EXACT  oblique-shock theory (inviscid, perfect gas).  Uniform freestream,
%           a straight shock at angle beta, uniform flow behind it parallel
%           to the wedge.  Computed here, then checked against NASA's table.
%
%    WIND   NASA's conventional finite-volume Euler solver (not kinetic),
%           grids A-D of the wedge02 grid-convergence study.  Read from the
%           binary PLOT3D files in nasa_source/wedge02/tar/wedge02.
%
%  WIND solution files are in PLOT3D nondimensional form:
%     rho/rho1,  rho*u/(rho1*a1),  e/(rho1*a1^2)
%  so p/(rho1*a1^2) = (gamma-1)*(e - rho|u|^2/2) and p/p1 = gamma * that.
%
%  Reference: NPARC Alliance Validation Archive, "Supersonic Wedge Flow",
%  https://www.grc.nasa.gov/WWW/wind/valid/wedge/wedge.html
%  Anderson, Modern Compressible Flow, Ch. 4 (oblique shock relations).
%  ========================================================================

clearvars; close all; clc;

thisFolder = fileparts(mfilename('fullpath'));
windFolder = fullfile(thisFolder,'nasa_source','wedge02','tar','wedge02');
outFolder  = fullfile(thisFolder,'benchmark_results');
if ~exist(outFolder,'dir'); mkdir(outFolder); end

gamma = 1.4;  M1 = 2.5;  delta = 15;       % freestream Mach, wedge half-angle (deg)
grids = {'A','B','C','D'};
gridDs = [0.02 0.01 0.005 0.0031];         % ft, wedge02 Table 1
xCut  = 0.8;                               % ft, station for the vertical cut

%% ---- 1. exact solution --------------------------------------------------
E = oblique_shock(M1, delta, gamma);

% Calibrate against NASA's published table before trusting anything below.
nasa = struct('beta',36.94490,'M2',1.873526,'p21',2.467500,'r21',1.866549,'T21',1.321958);
chk  = [E.beta-nasa.beta, E.M2-nasa.M2, E.p21-nasa.p21, E.r21-nasa.r21, E.T21-nasa.T21];
fprintf('Exact solution vs NASA table:\n');
fprintf('  beta  %.6f deg   (NASA %.5f)\n', E.beta, nasa.beta);
fprintf('  M2    %.7f       (NASA %.6f)\n', E.M2,   nasa.M2);
fprintf('  p2/p1 %.7f       (NASA %.6f)\n', E.p21,  nasa.p21);
fprintf('  r2/r1 %.7f       (NASA %.6f)\n', E.r21,  nasa.r21);
fprintf('  T2/T1 %.7f       (NASA %.6f)\n', E.T21,  nasa.T21);
assert(all(abs(chk) < 2e-6 + [1e-5 0 0 0 0]), ...
       'Exact solution disagrees with NASA table: %s', mat2str(chk,3));
fprintf('  -> agrees to the printed digits.\n\n');

writetable(struct2table(E), fullfile(outFolder,'exact_solution.csv'));

%% ---- 1b. calibrate p, rho, T against NASA's own extraction ---------------
% wedge01 (grid B, a separate run from wedge02 B) ships its solution together
% with NASA's cfpost extraction of p, rho and T along the wall, in dimensional
% fss units.  Our conversion from PLOT3D must reproduce it before any p/rho/T
% plot below is trusted.  Normalised by the first point (x = -0.5, frozen inflow).
w01 = fullfile(thisFolder,'nasa_source','wedge01','tar','wedge01');
[x01,~] = read_p3d_grid(fullfile(w01,'wedge.x.dat'), true);     % Fortran record markers
[q01,~] = read_p3d_q   (fullfile(w01,'wedge.q.dat'), size(x01), true);
S01 = primitive(q01, gamma);
ref = read_genplot(fullfile(w01,'wedge.prhoT.gen'));
mine = {S01.pp1(:,1), S01.rho(:,1), S01.Tt1(:,1)};
fprintf('p, rho, T reader check vs NASA wedge01 wedge.prhoT.gen (wall, %d points):\n', size(x01,1));
for k = 1:3
    assert(size(ref(k).xy,1) == size(x01,1) && max(abs(ref(k).xy(:,1) - x01(:,1))) < 1e-5, ...
           'wedge.prhoT.gen block %d does not match the wedge01 wall points', k);
    err = max(abs(mine{k} - ref(k).xy(:,2)/ref(k).xy(1,2)));
    fprintf('  %-22s max|diff| = %.1e\n', ref(k).name, err);
    assert(err < 1e-5, 'p/rho/T conversion disagrees with NASA (%s)', ref(k).name);
end
fprintf('  -> agrees.\n\n');

%% ---- 2-4. read WIND, verify the reader, build exact field on each grid ----
W = struct('name',{},'ds',{},'x',{},'y',{},'M',{},'pp1',{},'rho',{},'Tt1',{}, ...
           'u',{},'v',{},'V',{},'ang',{},'Mex',{},'pex',{},'rex',{},'Tex',{}, ...
           'uex',{},'vex',{},'Vex',{},'angex',{});
for k = 1:numel(grids)
    g = grids{k};
    [x,y]   = read_p3d_grid(fullfile(windFolder,sprintf('wedge.%s.x.bin',g)));
    [q,hdr] = read_p3d_q   (fullfile(windFolder,sprintf('wedge.%s.q.bin',g)), size(x));
    assert(abs(hdr(1)-M1) < 1e-5, 'Grid %s: q-file freestream Mach is %g', g, hdr(1));

    S = primitive(q, gamma);  M = S.M;

    % Reader check: NASA's own extraction of wall Mach (cfpost, j = 1).
    ref = readmatrix(fullfile(windFolder,sprintf('wmx%s.do',lower(g))),'FileType','text');
    assert(size(ref,1) == size(x,1), 'Grid %s: wmx has %d rows, grid has %d', g, size(ref,1), size(x,1));
    errX = max(abs(ref(:,1)-x(:,1)));  errM = max(abs(ref(:,2)-M(:,1)));
    fprintf('Grid %s  %3dx%3d  reader check vs wmx%s.do: max|dx| = %.1e, max|dM| = %.1e\n', ...
            g, size(x,1), size(x,2), lower(g), errX, errM);
    assert(errX < 1e-5 && errM < 1e-4, 'Grid %s: binary reader disagrees with NASA wall data', g);

    X = exact_state(E, x, y);
    W(end+1) = struct('name',g,'ds',gridDs(k),'x',x,'y',y,'M',M,'pp1',S.pp1, ...
                      'rho',S.rho,'Tt1',S.Tt1,'u',S.u,'v',S.v,'V',S.V,'ang',S.ang, ...
                      'Mex',X.M,'pex',X.p,'rex',X.rho,'Tex',X.T, ...
                      'uex',X.u,'vex',X.v,'Vex',X.V,'angex',X.ang); %#ok<SAGROW>
end
fprintf('\n');
% Velocities in units of a1, NASA frame.
save(fullfile(outFolder,'wind_benchmark.mat'), 'W', 'E', 'gamma', 'delta', 'xCut', '-v7');

%% ---- 5a. Mach contours: exact vs WIND (finest grid) -----------------------
F = W(end);
lev = linspace(1.75, 2.55, 33);
wedgeX = [0 1.0 1.0 0];  wedgeY = [0 0 tand(delta) 0];  % solid body, drawn on top

fig1 = figure('Name','Mach contours','Position',[80 80 1200 500]);
tl = tiledlayout(fig1,1,2,'TileSpacing','compact');
titles = {sprintf('Exact (oblique-shock theory), \\beta = %.3f^\\circ',E.beta), ...
          sprintf('WIND, grid %s (%d\\times%d, \\Deltas = %.4g ft)',F.name,size(F.x,1),size(F.x,2),F.ds)};
fields = {F.Mex, F.M};
for p = 1:2
    ax = nexttile(tl);
    contourf(ax, F.x, F.y, fields{p}, lev, 'LineColor','none'); hold(ax,'on');
    fill(ax, wedgeX, wedgeY, [0.6 0.6 0.6], 'EdgeColor','k');
    plot(ax, [0 1/tand(E.beta)], [0 1], 'w--', 'LineWidth',0.8);   % exact shock line
    axis(ax,'equal'); xlim(ax,[-0.5 1.0]); ylim(ax,[0 1.0]); clim(ax,lev([1 end]));
    xlabel(ax,'x (ft)'); ylabel(ax,'y (ft)'); title(ax,titles{p});
    xline(ax, xCut, 'k:');
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'Mach number';
colormap(fig1, turbo);
title(tl, 'Mach 2.5 over a 15^\circ wedge -- dashed: exact shock, dotted: cut station');

%% ---- 5b. Mach along the wall: exact vs WIND grids A-D ---------------------
fig2 = figure('Name','Wall Mach','Position',[100 100 900 520]); hold on; box on;
cols = lines(numel(W));
xe = [-0.5 0 0 1.0];  Me = [M1 M1 E.M2 E.M2];
plot(xe, Me, 'k-', 'LineWidth',2, 'DisplayName','Exact');
for k = 1:numel(W)
    plot(W(k).x(:,1), W(k).M(:,1), '-', 'Color',cols(k,:), 'LineWidth',1.1, ...
         'DisplayName',sprintf('WIND %s (\\Deltas = %.4g)',W(k).name,W(k).ds));
end
xlabel('x (ft)'); ylabel('Mach number at the wall (j = 1)');
title('Mach along symmetry plane and wedge surface');
legend('Location','northeast'); xlim([-0.5 1.0]); grid on;
% inset on the leading-edge corner, where WIND overshoots
axIn = axes('Position',[0.42 0.45 0.25 0.3]); box(axIn,'on'); hold(axIn,'on');
plot(axIn, xe, Me, 'k-', 'LineWidth',2);
for k = 1:numel(W); plot(axIn, W(k).x(:,1), W(k).M(:,1), '-', 'Color',cols(k,:)); end
xlim(axIn,[-0.05 0.15]); ylim(axIn,[1.75 2.6]); title(axIn,'leading edge','FontWeight','normal');

%% ---- 5c. pressure along a vertical cut through the shock ------------------
fig3 = figure('Name','Pressure cut','Position',[120 120 700 640]); hold on; box on;
% NASA's i = const grid lines are not vertical (grid D bows from x = 0.799 at
% the wall to 0.776 at the shock), so the exact profile is evaluated at the
% same grid points as WIND -- a fixed-x exact line puts the shock 0.017 ft high.
iD = nearest_i(W(end).x, xCut);
plot(W(end).pex(iD,:), W(end).y(iD,:), 'k-', 'LineWidth',2, ...
     'DisplayName',sprintf('Exact (along grid D line, x = %.3f-%.3f)', min(W(end).x(iD,:)), max(W(end).x(iD,:))));
for k = 1:numel(W)
    i = nearest_i(W(k).x, xCut);
    plot(W(k).pp1(i,:), W(k).y(i,:), '-', 'Color',cols(k,:), 'LineWidth',1.1, ...
         'DisplayName',sprintf('WIND %s (x = %.3f-%.3f)',W(k).name,min(W(k).x(i,:)),max(W(k).x(i,:))));
end
xlabel('p / p_1'); ylabel('y (ft)'); ylim([xCut*tand(delta) 1.0]); grid on;
title(sprintf('Static pressure along the grid line nearest x = %.2f ft at the wall',xCut));
legend('Location','southeast');

%% ---- 5d. pressure along the wall, and how close to freestream ahead of the tip
fig4 = figure('Name','Wall pressure','Position',[140 140 1200 520]);
tl4 = tiledlayout(fig4,1,2,'TileSpacing','compact');

ax = nexttile(tl4); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
plot(ax, [-0.5 0 0 1.0], [1 1 E.p21 E.p21], 'k-', 'LineWidth',2, 'DisplayName','Exact');
for k = 1:numel(W)
    plot(ax, W(k).x(:,1), W(k).pp1(:,1), '-', 'Color',cols(k,:), 'LineWidth',1.1, ...
         'DisplayName',sprintf('WIND %s (\\Deltas = %.4g)',W(k).name,W(k).ds));
end
xlabel(ax,'x (ft)'); ylabel(ax,'p / p_1 at the wall (j = 1)'); xlim(ax,[-0.5 1.0]); ylim(ax,[0.8 3.1]);
title(ax,'Wall pressure: symmetry plane, then wedge surface');
legend(ax,'Location','southeast');

% Deviation from freestream ahead of the tip.  NASA used a symmetry wall here,
% not a fixed freestream state, so any upstream pressure build-up could appear.
ax = nexttile(tl4); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
for k = 1:numel(W)
    up = W(k).x(:,1) < 0;
    semilogy(ax, W(k).x(up,1), max(abs(W(k).pp1(up,1) - 1), 1e-9), '.-', 'Color',cols(k,:), ...
             'MarkerSize',8, 'DisplayName',sprintf('WIND %s',W(k).name));
end
set(ax,'YScale','log'); xlim(ax,[-0.5 0]); ylim(ax,[1e-9 1]);
yline(ax, 1e-3, 'k:', '0.1% of freestream', 'LabelHorizontalAlignment','left', 'HandleVisibility','off');
xlabel(ax,'x (ft), ahead of the tip'); ylabel(ax,'|p/p_1 - 1|');
title(ax,'Departure from freestream pressure ahead of the tip');
legend(ax,'Location','northwest');

%% ---- 5e. p, rho, T, |V| contours: exact vs WIND (finest grid) -------------
% One row per quantity, each row with its own colour scale.  Contour levels
% start below freestream so the freestream region is filled, not blank.
Q = struct('field',{'pp1','rho','Tt1','V'}, 'exact',{'pex','rex','Tex','Vex'}, ...
           'label',{'p / p_1','\rho / \rho_1','T / T_1','|V| / a_1'}, ...
           'lev',{linspace(0.9,3.0,43), linspace(0.9,2.1,49), linspace(0.95,1.45,41), linspace(2.05,2.55,41)});
fig5 = figure('Name','p rho T V contours','Position',[60 40 720 1450]);
tl5 = tiledlayout(fig5, numel(Q), 1, 'TileSpacing','compact');
for r = 1:numel(Q)
    row = tiledlayout(tl5, 1, 2, 'TileSpacing','compact');  row.Layout.Tile = r;
    vals = {F.(Q(r).exact), F.(Q(r).field)};
    names = {'Exact', sprintf('WIND, grid %s',F.name)};
    for p = 1:2
        ax = nexttile(row);
        field_contour(ax, F.x, F.y, vals{p}, Q(r).lev, E, delta);
        title(ax, sprintf('%s: %s', names{p}, Q(r).label));
    end
    cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = Q(r).label;
end
colormap(fig5, turbo);
title(tl5, sprintf('Mach 2.5 over a 15^\\circ wedge -- exact vs WIND grid %s (%d\\times%d)', F.name, size(F.x,1), size(F.x,2)));

%% ---- 5f. rho, T, |V| and flow angle along the wall: exact vs WIND A-D --------
fig6 = figure('Name','Wall rho T V angle','Position',[160 60 1200 820]);
tl6 = tiledlayout(fig6, 2, 2, 'TileSpacing','compact');
Qw = struct('field',{'rho','Tt1','V','ang'}, 'jump',{[1 E.r21],[1 E.T21],[M1 E.M2*sqrt(E.T21)],[0 delta]}, ...
            'label',{'\rho / \rho_1','T / T_1','|V| / a_1','flow angle (deg)'});
for r = 1:numel(Qw)
    ax = nexttile(tl6); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    plot(ax, [-0.5 0 0 1.0], Qw(r).jump([1 1 2 2]), 'k-', 'LineWidth',2, 'DisplayName','Exact');
    for k = 1:numel(W)
        plot(ax, W(k).x(:,1), W(k).(Qw(r).field)(:,1), '-', 'Color',cols(k,:), 'LineWidth',1.1, ...
             'DisplayName',sprintf('WIND %s (\\Deltas = %.4g)',W(k).name,W(k).ds));
    end
    xlim(ax,[-0.5 1.0]); xlabel(ax,'x (ft)'); ylabel(ax,[Qw(r).label ' at the wall (j = 1)']);
end
legend(nexttile(tl6,1),'Location','southeast');
title(tl6, 'Along the symmetry plane (x < 0) and wedge surface (x > 0)');

%% ---- 5g. rho, T, u, v along the vertical cut through the shock ---------------
% Same grid lines as Figure 3 (exact evaluated at grid D's points, see 5c).
fig7 = figure('Name','Cut rho T u v','Position',[180 80 1400 620]);
tl7 = tiledlayout(fig7, 1, 4, 'TileSpacing','compact');
Qc = struct('field',{'rho','Tt1','u','v'}, 'exact',{'rex','Tex','uex','vex'}, ...
            'label',{'\rho / \rho_1','T / T_1','u / a_1','v / a_1'});
for r = 1:numel(Qc)
    ax = nexttile(tl7); hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    plot(ax, W(end).(Qc(r).exact)(iD,:), W(end).y(iD,:), 'k-', 'LineWidth',2, 'DisplayName','Exact');
    for k = 1:numel(W)
        i = nearest_i(W(k).x, xCut);
        plot(ax, W(k).(Qc(r).field)(i,:), W(k).y(i,:), '-', 'Color',cols(k,:), 'LineWidth',1.1, ...
             'DisplayName',sprintf('WIND %s',W(k).name));
    end
    xlabel(ax, Qc(r).label); ylim(ax,[xCut*tand(delta) 1.0]);
    if r == 1; ylabel(ax,'y (ft)'); legend(ax,'Location','southeast'); end
end
title(tl7, sprintf('Along the grid line nearest x = %.2f ft at the wall (velocity in NASA''s frame)', xCut));

%% ---- captions ---------------------------------------------------------------
add_caption(fig1, 0.09, ['Colour = Mach number.  Left: exact solution.  Right: NASA''s WIND solver on its finest grid.  ' ...
    'Red = incoming flow (M 2.5).  Blue = flow behind the shock (M 1.87).  Grey = the wedge.  ' ...
    'White dashes = exact shock position.  Dotted line = where the Figure 3 slice is taken (x \approx 0.8 ft).']);
add_caption(fig2, 0.11, ['Mach number along the bottom edge: flat ground ahead of the wedge (x < 0), then the wedge surface (x > 0).  ' ...
    'Exact: an instant drop from 2.5 to 1.87 at the wedge tip.  WIND: the drop is spread over a few cells and dips to ' ...
    'about 1.76 before recovering.  Finer grids make the dip narrower, not shallower.  Inset: close-up of the tip.']);
add_caption(fig3, 0.19, ['Pressure on a slice from the wedge surface (bottom) up to the top boundary, at x \approx 0.8 ft.  ' ...
    'Exact: a sharp step from 2.47 to 1 at the shock.  WIND: the step is spread over a few cells, with small wiggles ' ...
    'just below the shock; both shrink on finer grids.  The slice follows NASA''s grid line, which leans slightly (x range in legend).']);
add_caption(fig4, 0.11, ['Left: pressure along the bottom edge.  Exact: freestream (1) up to the tip, then an instant jump to 2.47 at the shock.  ' ...
    'WIND: the jump is spread over a few cells and overshoots to 2.97 just past the tip (20%, on every grid; finer grids make it narrower, not lower).  Right: how far the pressure ahead ' ...
    'of the tip departs from freestream (log scale; exact = 0).  NASA used a symmetry wall here, which allows a pressure build-up, ' ...
    'yet every grid stays within about 10^{-6} of freestream right up to the tip.']);
add_caption(fig5, 0.05, ['Left: exact solution.  Right: NASA''s WIND solver on its finest grid.  Rows: pressure, density, temperature, ' ...
    'flow speed (all relative to the incoming flow).  Behind the shock the exact flow is uniform: p 2.47, \rho 1.87, T 1.32, |V| 2.15.  ' ...
    'White dashes = exact shock.  Grey = the wedge.']);
add_caption(fig6, 0.09, ['Density, temperature, flow speed and flow direction along the bottom edge (x < 0 flat ground, x > 0 wedge surface).  ' ...
    'Exact: an instant jump at the tip, then flat.  WIND: the jump is spread over a few cells and overshoots in \rho and T (undershoots in |V|) ' ...
    'just past the tip on every grid.  Further along, T stays about 0.6% high and \rho 0.6% low on every grid while p is right: the tip overshoot leaves a thin ' ...
    'layer of hotter, lighter fluid on the surface (an entropy layer), which finer grids make thinner, not weaker.  Flow angle: 0 ahead of the tip, 15^\circ on the wedge.']);
add_caption(fig7, 0.12, ['Density, temperature and the two velocity components on the slice at x \approx 0.8 ft (same slice as Figure 3), wedge surface at the bottom.  ' ...
    'Exact: a sharp step at the shock.  Behind it u = 2.08, v = 0.56 (speed 2.15 at 15^\circ); ahead u = 2.5, v = 0.  ' ...
    'WIND spreads the step over a few cells; finer grids make it sharper.']);

%% ---- raw data export --------------------------------------------------------
% Units: x, y in ft; rho/rho1, u/a1, v/a1, p/p1, T/T1 (freestream-normalised).
for k = 1:numel(W)
    w = W(k);  [ni,nj] = size(w.x);  [I,J] = ndgrid(1:ni,1:nj);
    writetable(table(I(:),J(:),w.x(:),w.y(:),w.rho(:),w.u(:),w.v(:),w.pp1(:),w.Tt1(:),w.M(:), ...
                     w.Mex(:),w.pex(:),w.rex(:),w.uex(:),w.vex(:),w.Tex(:), 'VariableNames', ...
                     {'i','j','x_ft','y_ft','rho_rho1','u_a1','v_a1','p_p1','T_T1','Mach', ...
                      'Mach_exact','p_p1_exact','rho_rho1_exact','u_a1_exact','v_a1_exact','T_T1_exact'}), ...
               fullfile(outFolder,sprintf('wind_field_%s.csv',w.name)));
    writetable(table(w.x(:,1),w.y(:,1),w.M(:,1),w.Mex(:,1),w.pp1(:,1),w.pex(:,1), ...
                     w.rho(:,1),w.rex(:,1),w.Tt1(:,1),w.Tex(:,1),w.u(:,1),w.uex(:,1),w.v(:,1),w.vex(:,1), ...
                     'VariableNames',{'x_ft','y_ft','Mach_WIND','Mach_exact','p_p1_WIND','p_p1_exact', ...
                     'rho_rho1_WIND','rho_rho1_exact','T_T1_WIND','T_T1_exact','u_a1_WIND','u_a1_exact','v_a1_WIND','v_a1_exact'}), ...
               fullfile(outFolder,sprintf('wall_%s.csv',w.name)));
    i = nearest_i(w.x, xCut);
    writetable(table(w.x(i,:)',w.y(i,:)',w.pp1(i,:)',w.pex(i,:)',w.M(i,:)',w.Mex(i,:)', ...
                     w.rho(i,:)',w.rex(i,:)',w.Tt1(i,:)',w.Tex(i,:)',w.u(i,:)',w.uex(i,:)',w.v(i,:)',w.vex(i,:)', ...
                     'VariableNames',{'x_ft','y_ft','p_p1_WIND','p_p1_exact','Mach_WIND','Mach_exact', ...
                     'rho_rho1_WIND','rho_rho1_exact','T_T1_WIND','T_T1_exact','u_a1_WIND','u_a1_exact','v_a1_WIND','v_a1_exact'}), ...
               fullfile(outFolder,sprintf('cut_x%.2f_%s.csv',xCut,w.name)));
end
fprintf('Raw data written: wind_field_*.csv, wall_*.csv, cut_*.csv\n');

%% ---- save -----------------------------------------------------------------
figs = {fig1,'wedge_mach_contours'; fig2,'wedge_wall_mach'; fig3,'wedge_pressure_cut'; fig4,'wedge_wall_pressure'; ...
        fig5,'wedge_prhoTV_contours'; fig6,'wedge_wall_rhoTV'; fig7,'wedge_cut_rhoTuv'};
for k = 1:size(figs,1)
    savefig(figs{k,1}, fullfile(outFolder,[figs{k,2} '.fig']));
    exportgraphics(figs{k,1}, fullfile(outFolder,[figs{k,2} '.png']), 'Resolution',200);
end
fprintf('Figures written to %s\n', outFolder);

%% ========================================================================
function E = oblique_shock(M1, deltaDeg, gamma)
% Weak-shock solution of the theta-beta-M relation, then normal-shock jumps
% on the normal Mach component.  Anderson, Modern Compressible Flow, Ch. 4.
    th   = deg2rad(deltaDeg);
    f    = @(b) 2*cot(b).*(M1^2*sin(b).^2 - 1)./(M1^2*(gamma + cos(2*b)) + 2);   % tan(theta)
    mu   = asin(1/M1);                                  % Mach angle: zero deflection
    bMax = fminbnd(@(b) -f(b), mu, pi/2);               % maximum deflection
    assert(f(bMax) > tan(th), 'Wedge angle exceeds detachment angle: shock is detached');
    b    = fzero(@(b) f(b) - tan(th), [mu+1e-12, bMax]); % weak branch lies below bMax

    Mn1  = M1*sin(b);
    p21  = 1 + 2*gamma/(gamma+1)*(Mn1^2 - 1);
    r21  = (gamma+1)*Mn1^2 / ((gamma-1)*Mn1^2 + 2);
    Mn2  = sqrt((1 + (gamma-1)/2*Mn1^2) / (gamma*Mn1^2 - (gamma-1)/2));

    E = struct('M1',M1, 'delta',deltaDeg, 'gamma',gamma, 'beta',rad2deg(b), ...
               'M2',Mn2/sin(b - th), 'p21',p21, 'r21',r21, 'T21',p21/r21, ...
               'betaDetach',rad2deg(bMax), 'deltaDetach',rad2deg(atan(f(bMax))));
end

function S = exact_state(E, x, y)
% Exact field at points (x, y): freestream, or the uniform post-shock state
% (parallel to the wedge) where x > 0 and y < x tan(beta).  Velocities in a1.
    post = x > 0 & y < x*tand(E.beta);
    pick = @(a, b) a*(~post) + b*post;
    S.M   = pick(E.M1, E.M2);
    S.p   = pick(1, E.p21);
    S.rho = pick(1, E.r21);
    S.T   = pick(1, E.T21);
    S.V   = pick(E.M1, E.M2*sqrt(E.T21));       % |V|/a1 = M * a/a1
    S.ang = pick(0, E.delta);
    S.u   = S.V.*cosd(S.ang);  S.v = S.V.*sind(S.ang);
end

function S = primitive(q, gamma)
% PLOT3D conserved variables -> freestream-normalised primitives.
    S.rho = q(:,:,1);  S.u = q(:,:,2)./S.rho;  S.v = q(:,:,3)./S.rho;
    pnd   = (gamma-1)*(q(:,:,5) - 0.5*S.rho.*(S.u.^2+S.v.^2));   % p/(rho1*a1^2)
    S.M   = sqrt(S.u.^2+S.v.^2) ./ sqrt(gamma*pnd./S.rho);
    S.pp1 = gamma*pnd;
    S.Tt1 = S.pp1./S.rho;
    S.V   = sqrt(S.u.^2+S.v.^2);                % |V|/a1
    S.ang = atan2d(S.v, S.u);                   % flow angle, deg
end

function field_contour(ax, x, y, z, lev, E, delta)
% Filled contours with the wedge and the exact shock line drawn on top.
    contourf(ax, x, y, z, lev, 'LineColor','none'); hold(ax,'on');
    fill(ax, [0 1.0 1.0 0], [0 0 tand(delta) 0], [0.6 0.6 0.6], 'EdgeColor','k');
    plot(ax, [0 1/tand(E.beta)], [0 1], 'w--', 'LineWidth',0.8);
    axis(ax,'equal'); xlim(ax,[-0.5 1.0]); ylim(ax,[0 1.0]); clim(ax,lev([1 end]));
    xlabel(ax,'x (ft)'); ylabel(ax,'y (ft)');
end

function add_caption(fig, h, txt)
% Reserve the bottom fraction h of the figure and write a caption there.
    for c = fig.Children'
        if isa(c,'matlab.graphics.layout.TiledChartLayout')
            c.OuterPosition = [0 h 1 1-h];
        elseif isa(c,'matlab.graphics.axis.Axes')
            p = c.Position;  c.Position = [p(1), h + p(2)*(1-h), p(3), p(4)*(1-h)];
        end
    end
    annotation(fig, 'textbox', [0.03 0.005 0.94 h-0.01], 'String', txt, 'EdgeColor','none', ...
               'FontSize',10, 'VerticalAlignment','middle', 'FitBoxToText','off');
end

function i = nearest_i(x, x0)
% Index of the i = const grid line whose wall point (j = 1) is nearest x0.
    [~,i] = min(abs(x(:,1) - x0));
end

function [x,y] = read_p3d_grid(fn, markers)
% Big-endian PLOT3D grid, whole/single block.  Header ni nj nk, then x, y, z
% planes in single precision.  wedge02's files have no Fortran record markers
% (SGI form='system'); wedge01's do (markers = true: 4 bytes around each record).
    if nargin < 2; markers = false; end
    m = 4*markers;
    fid = fopen(fn,'r','ieee-be');  assert(fid > 0, 'Cannot open %s', fn);
    c = onCleanup(@() fclose(fid));
    fseek(fid,m,'cof');
    n = fread(fid,3,'int32')';  assert(n(3) == 1, '%s: expected nk = 1, got %d', fn, n(3));
    fseek(fid,2*m,'cof');
    x = reshape(fread(fid,n(1)*n(2),'single'), n(1), n(2));
    y = reshape(fread(fid,n(1)*n(2),'single'), n(1), n(2));
end

function [q,hdr] = read_p3d_q(fn, sz, markers)
% Matching PLOT3D solution.  Header ni nj nk, then Mach, alpha, Re, time,
% then five planes rho, rho*u, rho*v, rho*w, e (nondimensional).
    if nargin < 3; markers = false; end
    m = 4*markers;
    fid = fopen(fn,'r','ieee-be');  assert(fid > 0, 'Cannot open %s', fn);
    c = onCleanup(@() fclose(fid));
    fseek(fid,m,'cof');
    n = fread(fid,3,'int32')';
    assert(isequal(n(1:2), sz), '%s: q is %dx%d but grid is %dx%d', fn, n(1), n(2), sz(1), sz(2));
    fseek(fid,2*m,'cof');
    hdr = fread(fid,4,'single');
    fseek(fid,2*m,'cof');
    q   = reshape(fread(fid,n(1)*n(2)*5,'single'), n(1), n(2), 5);
end

function B = read_genplot(fn)
% NASA cfpost GENPLOT file.  Each block: title, x label, variable label, two
% more header lines, the point count, then x-value pairs.
    L = strtrim(readlines(fn));
    B = struct('name',{},'xy',{});  k = 1;
    while k + 5 <= numel(L)
        n = str2double(L(k+5));
        if startsWith(L(k+1),'x (') && ~isnan(n)
            B(end+1) = struct('name',L(k+2),'xy',str2double(split(L(k+6:k+5+n)))); %#ok<AGROW>
            k = k + 6 + n;
        else
            k = k + 1;
        end
    end
    assert(numel(B) == 3, '%s: expected 3 blocks (p, rho, T), found %d', fn, numel(B));
end
