function file = D2V9_Wedge_Solver(gridName, settings, file)
%% ========================================================================
%  KT-D2V9 DISCRETE BOLTZMANN SOLVER (WENO5-Z) -- MACH 2.5 FLOW OVER A 15° WEDGE
%  ========================================================================
%  Solves the NASA/NPARC supersonic wedge benchmark [5] on one grid with a discrete
%  Boltzmann method, prints its errors against the exact solution and saves the run.
%  Nine particle populations f_i move with fixed velocities c_i and relax toward the
%  Kataoka-Tsutahara equilibrium [1], which reproduces the Euler equations.
%
%  Normally called from make_final_results.m, which runs grids A-D.  Alone:
%    D2V9_Wedge_Solver('B')                                  % grid B, the finalized scheme
%    D2V9_Wedge_Solver('B', struct('CFL', 0.5), 'x.mat')     % any setting of Sec. 1 changed
%  gridName  'A', 'B', 'C' or 'D'.  With gridSet = 'wind' (Sec. 1) the cells match WIND's grids;
%            with 'square' they are the original square cells, 0.02, 0.01, 0.005, 0.0025 ft
%  settings  struct of any settings of Sec. 1 (default: none changed)
%  file      where the run is saved (default: results/wedge_<grid>.mat next to this file)
%
%  Each time step, in order:
%    1. Ghost cells   fill boundary values around the grid
%    2. Flux split    split each population's flux into right- and left-moving
%                     parts using one shared speed, alpha (Lax-Friedrichs)
%    3. WENO5-Z       reconstruct each population's parts at the cell faces, 5th order [8];
%                     the nine populations share one set of nonlinear weights at each face,
%                     taken from the smoothness of all nine, and the weights are frozen once
%                     the flow has settled, so the steady state converges [11]
%    4. Limiter       fall back toward 1st order only where density or
%                     pressure would go negative [3]
%    5. Update        finite-volume update, 3-stage SSP Runge-Kutta [4]
%    6. Collision     exact BGK relaxation toward equilibrium
%
%  Frame: rotated 15° clockwise, so the wedge face is the bottom edge of the
%  grid and the freestream arrives 15° downward.  Units: rho1 = p1 = T1 = 1.
%
%  References
%   [1] Kataoka & Tsutahara, Phys. Rev. E 69, 056702 (2004).     KT D2V9 model
%   [2] Fu, Hu & Adams, J. Comput. Phys. 305, 333 (2016).        TENO
%   [3] Hu, Adams & Shu, J. Comput. Phys. 242, 169 (2013).       positivity limiter
%   [4] Shu & Osher, J. Comput. Phys. 77, 439 (1988).            SSP-RK3
%   [5] NPARC Alliance Validation Archive, "Supersonic Wedge Flow",
%       https://www.grc.nasa.gov/WWW/wind/valid/wedge/wedge.html
%   [6] Anderson, Modern Compressible Flow, Ch. 4.               oblique shocks
%   [7] Jiang & Shu, J. Comput. Phys. 126, 202 (1996).           WENO5-JS
%   [8] Borges, Carmona, Costa & Don, J. Comput. Phys. 227, 3191 (2008).   WENO5-Z
%   [9] Qiu & Shu, J. Comput. Phys. 183, 187 (2002).             characteristic-wise reconstruction
%  [10] Zhang, Jiang & Shu, J. Sci. Comput. 47, 216 (2011).      upwind-biased eigenvectors, steady state
%  [11] Venkatakrishnan, J. Comput. Phys. 118, 120 (1995).       freezing limiters for steady state
%  [12] Cercignani, The Boltzmann Equation and Its Applications, Springer (1988), Ch. III.
%                                                                specular reflection at a wall
%  ========================================================================

if nargin < 2 || isempty(settings); settings = struct(); end
if nargin < 3 || isempty(file)
    file = fullfile(fileparts(mfilename('fullpath')), 'results', ['wedge_' gridName '.mat']);
end

%% 1. SETTINGS: the finalized scheme.  Any can be changed through 'settings'.
nFlow      = 10;         % run length, in flow-through times of the domain.  After the weights freeze the
                         %   residual falls ~1e3 per 0.85 time units (alpha = v2/sqrt(2) = 2.12).  At 5 the
                         %   residual stops at ~8e-6 (grid A); 10 reaches round-off (1.1e-12)
gamma      = 1.4;        % ratio of specific heats
tau        = 5e-6;       % BGK relaxation time
CFL        = 0.8;        % fraction of the largest stable time step
recon      = 'weno5z';   % face reconstruction of each population: 'teno5' [2], 'teno5s' (smooth cut-off),
                         %   'weno5js' [7], 'weno5z' [8].  A trailing 'c' ('weno5zc', ...) reconstructs
                         %   Euler characteristic variables instead [9]: an Euler-variable reference,
                         %   not a discrete Boltzmann scheme (assumes f = feq)
weights    = 'shared';   % per-population schemes: one set of nonlinear weights 'shared' by the nine
                         %   populations at each face, or each population's 'own'
CT         = 1e-5;       % TENO cut-off [2]
epsW       = [];         % epsilon in the nonlinear weights; [] = each scheme's usual value
                         %   (1e-40 for TENO5 [2] and WENO5-Z [8], 1e-6 for WENO5-JS [7])
eigState   = 'upwind';   % characteristic (Euler reference) variants: eigenvectors at the 'mean' of the two cells beside
                         %   a face, or at the 'upwind' one (simplified from [10])
printEvery = 100;        % steps between progress lines (and residual records)
initFile   = '';         % non-empty: start from the populations f saved in this .mat (same grid)
snapEvery  = 0;          % > 0: keep the density field every snapEvery steps (rhoSnap, tSnap) for diagnostics
xMax       = 1.0;        % outflow boundary, rotated frame (ft); the shock leaves through it
freezeAt   = 2;          % flow-throughs after which the nonlinear weights are frozen, so the scheme
                         %   becomes linear and can converge (as limiter freezing [11]); Inf = never
landOnEnd  = false;      % true: shorten the last step to land exactly on tEnd.  A short step relaxes
                         %   f only by exp(-h/tau).
gridSet    = 'square';   % 'square': square cells of 0.02, 0.01, 0.005, 0.0025 ft (the runs before
                         %   10 Nov 2026).  'wind': rectangular cells matching NASA WIND's grid of the
                         %   same letter (Sec. 4), for a comparison on identical resolution
wall       = 'mirror';   % wedge-face flux: 'mirror' ghost cells, split with alpha like any face; 'kinetic'
                         %   specular reflection: populations reaching the wall return mirrored (c_y -> -c_y)
v1 = 1;  v2 = 3;  eta0 = 2;    % KT D2V9 model constants [1]: axis speed v1, diagonal speed v2, rest-particle
                         %   internal energy eta0.  These are KT 2004's published values (Sec. IV)

for name = fieldnames(settings)'                % settings changed by the caller
    assert(exist(name{1}, 'var') == 1 && ~ismember(name{1}, {'gridName', 'settings', 'file'}), ...
           'Unknown setting: %s', name{1});
    eval([name{1} ' = settings.(name{1});']);
end
clear name
rc = struct('name', recon, 'CT', CT, 'eps', epsW, 'gamma', gamma, 'eig', eigState, ...
            'weights', weights, 'frozen', false);   % reconstruction settings

%% 2. KINETIC MODEL: Kataoka-Tsutahara D2V9 [1]
s  = v2/sqrt(2);                                % diagonal velocity component
kt.cx    = [0; -v1;   0; v1;  0; -s;  s; s; -s];    % particle velocities, x
kt.cy    = [0;   0; -v1;  0; v1; -s; -s; s;  s];    % particle velocities, y
kt.etaSq = [eta0^2; zeros(8,1)];                % internal energy, carried by the rest particle
kt.b     = 2/(gamma - 1);                       % internal degrees of freedom
kt.v1 = v1;  kt.v2 = v2;  kt.eta0 = eta0;
kt.Mom   = [ones(9,1), kt.cx, kt.cy, (kt.cx.^2 + kt.cy.^2 + kt.etaSq)/2];   % f -> [rho, rho*u, rho*v, E]
kt.alpha = max(abs([kt.cx; kt.cy]));            % fastest particle speed = shared dissipation speed
kt.mirror = [1 2 5 4 3 9 8 7 6];                % population index after reflecting c_y -> -c_y
check_moments(kt);                              % confirm the 9 moment constraints of [1]
rc.kt = kt;                                     % characteristic variants build equilibria at faces
if endsWith(recon, 'c'); check_eigenvectors(gamma); end

%% 3. EXACT SOLUTION [6]
M1 = 2.5;  wedge = 15;                          % freestream Mach, wedge half-angle (deg)
ex = oblique_shock(M1, wedge, gamma);           % shock angle and post-shock ratios
assert(abs(ex.beta - 36.94490) < 2e-5 && abs(ex.M2 - 1.873526) < 2e-6, ...
       'Exact solution disagrees with NASA''s table');
shockAngle = ex.beta - wedge;                   % shock angle above the wall, rotated frame
u2 = ex.M2*sqrt(gamma*ex.T21);                  % post-shock speed, parallel to the wall

%% 4. GRID (rotated frame)
% 'wind': WIND's grids (NASA wedge02) turned into this frame are body-fitted, not Cartesian.  Their
% spacing along the wedge face (dx) is nearly uniform; normal to it (dy) it shrinks with height.
% The cells here take the median of each over the region where errors are measured (x 0-0.95,
% y 0-0.55 ft), measured from data/wind_benchmark.mat, so both codes put the same number of cells
% there.  The wedge tip sits on a cell face and the wall is a cell face, as on WIND's grids.
switch gridSet
    case 'square'                               % NASA grid spacings, square cells
        spacing = struct('A', 0.02, 'B', 0.01, 'C', 0.005, 'D', 0.0025);
        dx = spacing.(gridName);  dy = dx;
    case 'wind'                                 % [along the wall, normal to it], ft
        spacing = struct('A', [0.019181 0.016949], 'B', [0.009594 0.008489], ...
                         'C', [0.004821 0.004246], 'D', [0.002989 0.002629]);
        dx = spacing.(gridName)(1);  dy = spacing.(gridName)(2);
    otherwise
        error('Unknown gridSet: %s', gridSet);
end
xMin = -0.2;  yMax = 0.6;                       % leading edge at x = 0, on a cell face; xMax in Sec. 1
if abs(xMin/dx - round(xMin/dx)) > 1e-9         % a spacing that does not divide 0.2 ft: start a
    xMin = -ceil(-xMin/dx)*dx;                  %   little further upstream, so the tip still
end                                             %   lies on a cell face
Nx = round((xMax - xMin)/dx);                   % cells in x
Ny = round(yMax/dy);                            % cells in y
xc = xMin + ((1:Nx) - 0.5)*dx;                  % cell-centre x
yc = ((1:Ny) - 0.5)*dy;                         % cell-centre y
[X, Y] = ndgrid(xc, yc);                        % X(i,j), Y(i,j) of cell (i,j)

%% 5. INITIAL CONDITION: uniform freestream everywhere
U1  = M1*sqrt(gamma);                           % freestream speed
ux1 =  U1*cosd(wedge);                          % aimed 15° downward
uy1 = -U1*sind(wedge);
f = equilibrium(kt, ones(Nx*Ny,1), ux1*ones(Nx*Ny,1), uy1*ones(Nx*Ny,1), ones(Nx*Ny,1));
f = reshape(f, Nx, Ny, 9);                      % populations, cell by cell
if ~isempty(initFile)                           % or continue an earlier run
    f0 = load(initFile, 'f');
    assert(isequal(size(f0.f), size(f)), 'initFile is for a different grid');
    f = f0.f;  clear f0
end

%% 6. BOUNDARY CONDITIONS
bc.fInf   = equilibrium(kt, 1, ux1, uy1, 1);    % freestream populations: left, top, bottom ahead of tip
bc.isWall = xc(:) > 0;                          % bottom cells lying on the wedge face (slip wall)
bc.wall   = wall;                               % how the wall-face flux is formed (Sec. 1)
check_wall(f, kt, bc, rc);                      % wall must pass no mass, shear or energy

%% 7. TIME STEP
if dx == dy                                     % positivity limit of the 2D Lax-Friedrichs flux [3]
    dt = CFL*dx/(4*kt.alpha);                   %   (square cells: the form used before 10 Nov 2026)
else
    dt = CFL/(2*kt.alpha*(1/dx + 1/dy));        % the same limit for rectangular cells
end
cellSize = struct('dx', dx, 'dy', dy);              % cell size, for transport
tFlow = (xMax - xMin)/ux1;                      % time for the flow to cross the domain
tEnd  = nFlow*tFlow;
fprintf('Grid %s (%s): %d x %d cells, dx = %.6f, dy = %.6f, dt = %.3e, %d steps, reconstruction %s\n', ...
        gridName, gridSet, Nx, Ny, dx, dy, dt, ceil(tEnd/dt), recon);

%% 8. TIME LOOP: SSP-RK3 [4], collision after every stage
% hist: [time, residual, dropped, flipped, interior residual].  The residual is
% mean |d rho/dt| over the single step just taken (a window of many steps
% understates it when the solution oscillates); the interior residual leaves
% out the cells beyond x = 0.95, next to the outflow boundary.  'dropped' is
% the share of x-face reconstructions behind the shock (the plateau of Sec. 9)
% that discard at least one candidate stencil; 'flipped' is the share whose
% keep/drop choice changed since the previous record.  Both are NaN for
% schemes that never drop a candidate.
plateau = X > 0.4 & X < 0.95 & Y > 0.2*X*tand(shockAngle) & Y < 0.8*X*tand(shockAngle);
t = 0;  step = 0;  hist = [];  rhoSnap = [];  tSnap = [];
dropOld = stencil_drops(f, bc, kt, rc, plateau);  wallClock = tic;
while t < tEnd - 1e-12
    h = dt;                                     % full steps: the run ends within one step past tEnd,
    if landOnEnd; h = min(dt, tEnd - t); end    %   since a step much shorter than tau would leave f out of equilibrium
    if ~rc.frozen && t >= freezeAt*tFlow        % from here on, each face keeps the weights it
        rc.frozen = true;  frozen_weights('reset');   % gets in the next call
        fprintf('  weights frozen at t = %.3f (%.2f flow-throughs)\n', t, t/tFlow);
    end
    record = mod(step + 1, printEvery) == 0 || t + h >= tEnd - 1e-12;   % this step is recorded
    if record; rhoOld = sum(f, 3); end
    f1 = collide(f + h*transport(f, kt, bc, cellSize, h, rc), kt, h, tau);
    f2 = collide(3/4*f + 1/4*(f1 + h*transport(f1, kt, bc, cellSize, h, rc)), kt, h, tau);
    f  = collide(1/3*f + 2/3*(f2 + h*transport(f2, kt, bc, cellSize, h, rc)), kt, h, tau);
    t = t + h;  step = step + 1;
    if snapEvery > 0 && mod(step, snapEvery) == 0
        rhoSnap = cat(3, rhoSnap, sum(f, 3));  tSnap(end+1) = t;   %#ok<AGROW>
    end

    if record
        rho  = sum(f, 3);
        resMap = abs(rho - rhoOld)/h;          % |d rho / dt| of each cell over this step
        res  = mean(resMap(:));
        drop = stencil_drops(f, bc, kt, rc, plateau);
        dd   = [NaN NaN];
        if ~isempty(drop); dd = [mean(drop), mean(xor(drop, dropOld))]; end
        hist = [hist; t, res, dd, mean(resMap(X <= 0.95))];   %#ok<AGROW>
        dropOld = drop;
        fprintf('  step %6d  t = %.3f (%3.0f%%)  |drho/dt| = %.2e  dropped %.3f  flipped %.3f  %.0f s\n', ...
                step, t, 100*t/tEnd, res, hist(end,3), hist(end,4), toc(wallClock));
    end
end

%% 9. RESULTS: compare with the exact solution
[rho, ux, uy, T] = macroscopic(kt, reshape(f, [], 9));
rho = reshape(rho, Nx, Ny);  ux = reshape(ux, Nx, Ny);
uy  = reshape(uy, Nx, Ny);   T  = reshape(T, Nx, Ny);
p    = rho.*T;                                  % pressure (ideal gas, R = 1)
Mach = hypot(ux, uy)./sqrt(gamma*T);
flowAngle = atan2d(uy, ux);                     % exact: 0 behind the shock

hShock  = X*tand(shockAngle);                   % exact shock height above each cell
plateau = X > 0.4 & X < 0.95 & Y > 0.2*hShock & Y < 0.8*hShock;   % behind the shock, away from it and the wall
ahead   = Y > hShock + 4*dy | X < -2*dx;        % clearly ahead of the shock
measuredAngle = fit_shock_angle(p, xc, yc, 0.5*(1 + ex.p21));

fprintf('\nRESULTS (grid %s, t = %.3f, %.1f min)\n', gridName, t, toc(wallClock)/60);
fprintf('  shock angle    %.4f deg   (exact %.4f)\n', measuredAngle + wedge, ex.beta);
print_error('rho behind shock', rho(plateau), ex.r21);
print_error('p   behind shock', p(plateau), ex.p21);
print_error('T   behind shock', T(plateau), ex.T21);
print_error('M   behind shock', Mach(plateau), ex.M2);
fprintf('  flow angle behind shock: mean %+.4f deg (exact 0)\n', mean(flowAngle(plateau)));
fprintf('  ahead of the shock: max|p - 1| = %.2e\n', max(abs(p(ahead) - 1)));
fprintf('  minimum Mach anywhere: %.4f\n', min(Mach(:)));
% Ripple size: spread of T behind the shock, and wall-pressure wander along the
% wedge (first cell row, x 0.4-0.95), both in % of the exact value.
wallRow = xc > 0.4 & xc < 0.95;
ripple  = [100*std(T(plateau))/ex.T21, 100*max(abs(p(wallRow,1) - ex.p21))/ex.p21];
fprintf('  ripples: std(T) behind shock %.3f%%, wall p max deviation %.2f%%\n', ripple);

%% 10. SAVE
folder = fileparts(file);
if ~isempty(folder) && ~isfolder(folder); mkdir(folder); end
save(file, ...
     'f', 'rho', 'ux', 'uy', 'T', 'p', 'Mach', 'X', 'Y', 'xc', 'yc', 'dx', 'dy', 'gridSet', 'hist', ...
     'ex', 'gridName', 'nFlow', 'tau', 'CFL', 'CT', 'recon', 'weights', 'epsW', 'eigState', 'freezeAt', 'landOnEnd', 'wall', 'initFile', 'ripple', 'measuredAngle', ...
     'v1', 'v2', 'eta0', 'resMap', 'rhoSnap', 'tSnap', '-v7');
fprintf('Saved %s\n', file);
end

%% ========================================================================
%  FUNCTIONS, in the order they are first used
%  ========================================================================

function check_moments(kt)
% Check the equilibrium against the 9 moment constraints of [1], Eqs. (18a)-(18e).
    rho = 0.8;  u = 0.35;  v = -0.20;  T = 1.3;  b = kt.b;    % an arbitrary test state
    feq = equilibrium(kt, rho, u, v, T)';
    c2  = kt.cx.^2 + kt.cy.^2 + kt.etaSq;
    q   = rho*((b + 2)*T + u^2 + v^2);
    got  = [sum(feq), sum(feq.*kt.cx), sum(feq.*kt.cy), ...
            sum(feq.*kt.cx.^2), sum(feq.*kt.cx.*kt.cy), sum(feq.*kt.cy.^2), ...
            sum(feq.*c2), sum(feq.*c2.*kt.cx), sum(feq.*c2.*kt.cy)];
    want = [rho, rho*u, rho*v, ...
            rho*T + rho*u^2, rho*u*v, rho*T + rho*v^2, ...
            rho*(b*T + u^2 + v^2), q*u, q*v];
    assert(max(abs(got - want)) < 1e-10, 'KT moment constraints fail');
    fprintf('KT model check passed (9 moment constraints).\n');
end

function feq = equilibrium(kt, rho, ux, uy, T)
% Kataoka-Tsutahara equilibrium [1], Eqs. (23)-(24):  feq_i = rho*(A_i + B_i*(u.c_i) + D_i*(u.c_i)^2)
% Inputs are column vectors (one row per cell); output is N-by-9.
    b = kt.b;  v1s = kt.v1^2;  v2s = kt.v2^2;  e0s = kt.eta0^2;
    uSq = ux.^2 + uy.^2;
    N   = numel(rho);
    A = zeros(N, 9);                            % Eq. (24a); note axis terms use v2, diagonals v1
    A(:,1)   = (b - 2)*T/e0s;                                                          % rest particle
    A(:,2:5) = repmat((-v2s + ((b-2)*v2s/e0s + 2)*T + (v2s/v1s)*uSq)/(4*(v1s - v2s)), 1, 4);  % axes
    A(:,6:9) = repmat((-v1s + ((b-2)*v1s/e0s + 2)*T + (v1s/v2s)*uSq)/(4*(v2s - v1s)), 1, 4);  % diagonals
    B = zeros(N, 9);                            % Eq. (24b)
    B(:,2:5) = repmat((-v2s + (b + 2)*T + uSq)/(2*v1s*(v1s - v2s)), 1, 4);
    B(:,6:9) = repmat((-v1s + (b + 2)*T + uSq)/(2*v2s*(v2s - v1s)), 1, 4);
    D = [0, repmat(1/(2*kt.v1^4), 1, 4), repmat(1/(2*kt.v2^4), 1, 4)];   % Eq. (24c)
    feq = zeros(N, 9);
    for i = 1:9
        uc = ux*kt.cx(i) + uy*kt.cy(i);         % u . c_i
        feq(:,i) = rho.*(A(:,i) + B(:,i).*uc + D(i)*uc.^2);
    end
end

function E = oblique_shock(M1, wedge, gamma)
% Exact attached oblique shock [6]: weak root of theta-beta-M, then normal-shock jumps.
    th   = deg2rad(wedge);
    tanT = @(bt) 2*cot(bt).*(M1^2*sin(bt).^2 - 1)./(M1^2*(gamma + cos(2*bt)) + 2);  % tan(theta) vs beta
    mu   = asin(1/M1);                          % Mach angle: zero deflection
    bMax = fminbnd(@(bt) -tanT(bt), mu, pi/2);  % beta at maximum deflection
    beta = fzero(@(bt) tanT(bt) - tan(th), [mu + 1e-12, bMax]);   % weak shock lies below bMax
    Mn1  = M1*sin(beta);                        % Mach number normal to the shock
    p21  = 1 + 2*gamma/(gamma + 1)*(Mn1^2 - 1);
    r21  = (gamma + 1)*Mn1^2/((gamma - 1)*Mn1^2 + 2);
    Mn2  = sqrt((1 + (gamma - 1)/2*Mn1^2)/(gamma*Mn1^2 - (gamma - 1)/2));
    E = struct('beta', rad2deg(beta), 'M2', Mn2/sin(beta - th), ...
               'p21', p21, 'r21', r21, 'T21', p21/r21);
end

function check_wall(f, kt, bc, rc)
% The slip wall must pass zero mass, shear (x-momentum) and energy flux.
    fy = permute(add_ghosts_y(f, kt, bc), [2 1 3]);       % y along dimension 1
    [Fhigh, Flow] = face_fluxes(fy, kt.cy, kt.alpha, rc);
    for F = {Fhigh, Flow}
        Fwall = reshape(F{1}(1, bc.isWall, :), [], 9);    % bottom faces of wall cells
        leak  = max(abs(Fwall*kt.Mom(:, [1 2 4])), [], 'all');   % mass, x-momentum, energy
        assert(leak < 1e-12, 'Wall leaks: %.2e', leak);
    end
    fprintf('Wall check passed (no mass, shear or energy through the wedge face).\n');
end

function dfdt = transport(f, kt, bc, cellSize, dt, rc)
% Right-hand side of df_i/dt = -d(cx_i f_i)/dx - d(cy_i f_i)/dy  (steps 1-5 of the header).
    % 1. ghost cells
    fx = add_ghosts_x(f, bc);                               % (Nx+6) x Ny x 9
    fy = permute(add_ghosts_y(f, kt, bc), [2 1 3]);         % (Ny+6) x Nx x 9, y along dimension 1
    % 2-3. split fluxes, reconstructed with rc.name and with 1st order
    [FxHigh, FxLow] = face_fluxes(fx, kt.cx, kt.alpha, rc); % (Nx+1) x Ny x 9
    if strcmp(bc.wall, 'kinetic')                           % wall faces: specular reflection
        [FyHigh, FyLow, GmHigh, GmLow] = face_fluxes(fy, kt.cy, kt.alpha, rc);
        FyHigh(1, bc.isWall, :) = kinetic_wall(GmHigh(1, bc.isWall, :), kt);
        FyLow(1, bc.isWall, :)  = kinetic_wall(GmLow(1, bc.isWall, :), kt);
    else
        [FyHigh, FyLow] = face_fluxes(fy, kt.cy, kt.alpha, rc); % (Ny+1) x Nx x 9
    end
    FyHigh = permute(FyHigh, [2 1 3]);                      % back to Nx x (Ny+1) x 9
    FyLow  = permute(FyLow,  [2 1 3]);
    % 4. positivity limiter: theta = 1 keeps 5th order, theta = 0 falls back to 1st order
    % The cell update is a weighted average of four one-face updates (weights 1/dx and 1/dy),
    % each with the factor lam = 2 dt (1/dx + 1/dy), which is 4 dt/dx for square cells
    if cellSize.dx == cellSize.dy; lam = 4*dt/cellSize.dx; else; lam = 2*dt*(1/cellSize.dx + 1/cellSize.dy); end
    thetaX = limiter(f, FxHigh, FxLow, kt.cx, kt, lam, 1);
    thetaY = limiter(f, FyHigh, FyLow, kt.cy, kt, lam, 2);
    Fx = FxLow + thetaX.*(FxHigh - FxLow);
    Fy = FyLow + thetaY.*(FyHigh - FyLow);
    % 5. finite-volume flux difference
    dfdt = -(Fx(2:end, :, :) - Fx(1:end-1, :, :))/cellSize.dx - (Fy(:, 2:end, :) - Fy(:, 1:end-1, :))/cellSize.dy;
end

function fG = add_ghosts_x(f, bc)
% Three ghost columns at each x-end: freestream in at the left, copy of the last column at the right.
    [~, Ny, Q] = size(f);
    left  = repmat(reshape(bc.fInf, 1, 1, Q), 3, Ny, 1);  % inflow: fixed freestream
    right = repmat(f(end, :, :), 3, 1, 1);                % supersonic outflow: zero gradient
    fG = cat(1, left, f, right);
end

function fG = add_ghosts_y(f, kt, bc)
% Three ghost rows at each y-end: freestream on top and ahead of the tip, mirror on the wedge face.
    [Nx, ~, Q] = size(f);
    bottom = repmat(reshape(bc.fInf, 1, 1, Q), Nx, 3, 1); % ahead of the tip: freestream
    bottom(bc.isWall, :, :) = f(bc.isWall, [3 2 1], kt.mirror);   % wall: rows 3,2,1 reflected (c_y -> -c_y)
    top = repmat(reshape(bc.fInf, 1, 1, Q), Nx, 3, 1);    % top: freestream (flow enters here)
    fG = cat(2, bottom, f, top);
end

function [Fhigh, Flow, GmHigh, GmLow] = face_fluxes(fG, c, alpha, rc)
% Face fluxes along dimension 1 of fG (which has 3 ghost cells at each end).
% Lax-Friedrichs split: g+ = (c + alpha) f/2 moves right, g- = (c - alpha) f/2 moves left.
% Fhigh reconstructs both parts at 5th order (rc.name), with weights shared by
% the populations or each population's own (rc.weights); Flow takes them from
% the neighbouring cells (1st order).  GmHigh, GmLow, if asked for, are the g- parts
% alone (the populations arriving from the right of each face), for kinetic_wall.
    if endsWith(rc.name, 'c')                   % characteristic-wise variants [9] (Euler reference)
        assert(nargout <= 2, 'The kinetic wall needs a population reconstruction');
        [Fhigh, Flow] = face_fluxes_char(fG, c, isequal(c, rc.kt.cx), alpha, rc);
        return
    end
    [Np, M, Q] = size(fG);
    N = Np - 6;                                 % real cells
    iL = (3:N+3)';                              % cell just left of each of the N+1 faces
    iR = iL + 1;                                % cell just right of each face
    Fhigh = zeros(N+1, M, Q);  Flow = zeros(N+1, M, Q);
    dirTag = 'y';  if isequal(c, rc.kt.cx); dirTag = 'x'; end   % names the frozen-weight store
    gPlus = zeros(Np, M, Q);  gMinus = gPlus;
    for i = 1:Q
        gPlus(:, :, i)  = 0.5*(c(i) + alpha)*fG(:, :, i);
        gMinus(:, :, i) = 0.5*(c(i) - alpha)*fG(:, :, i);
        Flow(:, :, i)   = gPlus(iL, :, i) + gMinus(iR, :, i);
    end
    wantGm = nargout > 2;
    if wantGm; GmHigh = zeros(N+1, M, Q);  GmLow = gMinus(iR, :, :); end
    if strcmp(rc.weights, 'shared')             % one set of weights per face and side, for all nine
        WP = shared_weights(gPlus, iL, +1, rc, [dirTag 'sp']);
        WM = shared_weights(gMinus, iR, -1, rc, [dirTag 'sm']);
        for i = 1:Q
            [p0, p1, p2] = candidates(gPlus(:, :, i), iL, +1);
            [m0, m1, m2] = candidates(gMinus(:, :, i), iR, -1);
            Fhigh(:, :, i) = WP{1}.*p0 + WP{2}.*p1 + WP{3}.*p2 + WM{1}.*m0 + WM{2}.*m1 + WM{3}.*m2;
            if wantGm; GmHigh(:, :, i) = WM{1}.*m0 + WM{2}.*m1 + WM{3}.*m2; end
        end
        return
    end
    for i = 1:Q                                 % each population its own weights
        key = sprintf('%s%d', dirTag, i);       % direction and population
        gm = reconstruct(gMinus(:, :, i), iR, -1, rc, [key 'm']);
        Fhigh(:, :, i) = reconstruct(gPlus(:, :, i), iL, +1, rc, [key 'p']) + gm;
        if wantGm; GmHigh(:, :, i) = gm; end
    end
end

function F = kinetic_wall(Gm, kt)
% Wall-face flux of a slip wall by specular reflection [12]: the populations arriving at the
% wall (c_y < 0) are the interior side's reconstructed values, f = 2 g-/(c_y - alpha), and each
% leaves again as its mirror image (c_y -> -c_y).  Mass, energy and shear fluxes are zero by
% construction; the normal-momentum flux is 2 sum_{c_y<0} c_y^2 f, the pressure those
% populations put on the wall.  Gm: g- at the wall faces (1 x faces x 9).
    F   = zeros(size(Gm));
    in  = find(kt.cy < 0);                      % populations reaching the wall
    out = kt.mirror(in);                        % the same populations after reflection
    for k = 1:numel(in)
        f = 2*Gm(:, :, in(k))/(kt.cy(in(k)) - kt.alpha);
        F(:, :, in(k))  = kt.cy(in(k))*f;
        F(:, :, out(k)) = kt.cy(out(k))*f;
    end
end

function W = shared_weights(G, i, d, rc, key)
% Nonlinear weights shared by all populations at each face (d, i as in reconstruct).
% Each population's smoothness indicators are divided by the square of its own mean
% stencil value, so every population counts equally whatever its size, and summed
% over the populations; the scheme's weight formula is then applied to the sums.
% A face therefore uses the same candidate stencils for every population: where
% any population sees the shock, all of them avoid it.  Kept once rc.frozen is set.
    if rc.frozen
        W = frozen_weights('get', key);
        if ~isempty(W); return; end
    end
    B = {0, 0, 0};
    for q = 1:size(G, 3)
        g = G(:, :, q);
        gm2 = g(i - 2*d, :);  gm1 = g(i - d, :);  g0 = g(i, :);  gp1 = g(i + d, :);  gp2 = g(i + 2*d, :);
        scale = ((abs(gm2) + abs(gm1) + abs(g0) + abs(gp1) + abs(gp2))/5).^2 + realmin;
        B{1} = B{1} + (13/12*(gm1 - 2*g0  + gp1).^2 + 1/4*(gm1 - gp1).^2)./scale;
        B{2} = B{2} + (13/12*(g0  - 2*gp1 + gp2).^2 + 1/4*(3*g0 - 4*gp1 + gp2).^2)./scale;
        B{3} = B{3} + (13/12*(gm2 - 2*gm1 + g0 ).^2 + 1/4*(gm2 - 4*gm1 + 3*g0).^2)./scale;
    end
    tau5 = abs(B{2} - B{3});                    % as in weno5 and teno5
    switch rc.name
        case 'weno5z'
            e = 1e-40;  if ~isempty(rc.eps); e = rc.eps; end
            a = {0.6*(1 + tau5./(B{1} + e)), 0.3*(1 + tau5./(B{2} + e)), 0.1*(1 + tau5./(B{3} + e))};
        case 'weno5js'
            e = 1e-6;   if ~isempty(rc.eps); e = rc.eps; end
            a = {0.6./(e + B{1}).^2, 0.3./(e + B{2}).^2, 0.1./(e + B{3}).^2};
        case 'teno5'
            e = 1e-40;  if ~isempty(rc.eps); e = rc.eps; end
            r = cellfun(@(b) 1 + tau5./(b + e), B, 'UniformOutput', false);
            rMax = max(max(r{1}, r{2}), r{3});
            s = cellfun(@(x) (x./rMax).^6, r, 'UniformOutput', false);
            S = s{1} + s{2} + s{3};
            a = {0.6*(s{1}./S >= rc.CT), 0.3*(s{2}./S >= rc.CT), 0.1*(s{3}./S >= rc.CT)};
        otherwise
            error('Shared weights are not defined for %s', rc.name);
    end
    S = a{1} + a{2} + a{3};
    W = {a{1}./S, a{2}./S, a{3}./S};
    if rc.frozen; frozen_weights('set', key, W); end
end

function q = reconstruct(g, i, d, rc, key)
% Face value from the five cells around cells i, by the scheme named in rc.
% Once rc.frozen is set, each call site (key) computes its normalised weights
% once, keeps them, and from then on only re-evaluates the candidates.
    if rc.frozen
        W = frozen_weights('get', key);
        if isempty(W)
            switch rc.name
                case {'teno5', 'teno5s'}; [~, ~, W] = teno5(g, i, d, rc.CT, strcmp(rc.name, 'teno5s'), rc.eps);
                case 'weno5js';           [~, W] = weno5(g, i, d, false, rc.eps);
                case 'weno5z';            [~, W] = weno5(g, i, d, true, rc.eps);
            end
            frozen_weights('set', key, W);
        end
        [q0, q1, q2] = candidates(g, i, d);
        q = W{1}.*q0 + W{2}.*q1 + W{3}.*q2;
        return
    end
    switch rc.name
        case 'teno5';   q = teno5(g, i, d, rc.CT, false, rc.eps);
        case 'teno5s';  q = teno5(g, i, d, rc.CT, true, rc.eps);
        case 'weno5js'; q = weno5(g, i, d, false, rc.eps);
        case 'weno5z';  q = weno5(g, i, d, true, rc.eps);
        otherwise;      error('Unknown reconstruction: %s', rc.name);
    end
end

function [q0, q1, q2] = candidates(g, i, d)
% The three 3-cell candidate reconstructions shared by teno5 and weno5.
    gm2 = g(i - 2*d, :);  gm1 = g(i - d, :);  g0 = g(i, :);  gp1 = g(i + d, :);  gp2 = g(i + 2*d, :);
    q0 = (  -gm1 + 5*g0  + 2*gp1)/6;
    q1 = ( 2*g0  + 5*gp1 -   gp2)/6;
    q2 = ( 2*gm2 - 7*gm1 + 11*g0)/6;
end

function W = frozen_weights(cmd, key, W)
% Store of the reconstruction weights kept once freezing starts ('reset', 'get', 'set').
    persistent store
    if isempty(store) || strcmp(cmd, 'reset'); store = struct(); end
    switch cmd
        case 'get'; if isfield(store, key); W = store.(key); else; W = []; end
        case 'set'; store.(key) = W;
    end
end

function [Fhigh, Flow] = face_fluxes_char(fG, c, normalIsX, alpha, rc)
% Face fluxes along dimension 1 of fG, reconstructed in characteristic variables [9]
% instead of population by population.  The cell moments U = [rho, rho*un, rho*ut, E]
% (un along dimension 1) are projected on the left eigenvectors of the Euler flux
% Jacobian at each face, reconstructed there with rc's scheme, projected back, and
% turned into equilibrium populations on each side of the face.  The split flux then
% follows as in face_fluxes:  F_i = (c_i + alpha) feq_i(U_L)/2 + (c_i - alpha) feq_i(U_R)/2.
% In the Euler limit (f = feq after every collision) the 1st-order flux is unchanged.
    kt = rc.kt;  base = rc;  base.name = rc.name(1:end-1);   % scheme applied to each wave
    [Np, M, Q] = size(fG);
    N  = Np - 6;
    iL = (3:N+3)';  iR = iL + 1;
    if normalIsX; cn = kt.cx; ct = kt.cy; else; cn = kt.cy; ct = kt.cx; end
    Mn = [ones(Q,1), cn, ct, (kt.cx.^2 + kt.cy.^2 + kt.etaSq)/2];
    U  = reshape(reshape(fG, [], Q)*Mn, Np, M, 4);          % cell moments, normal first
    UA = U(iL,:,:);  UB = U(iR,:,:);
    if strcmp(rc.eig, 'upwind')                 % [10], simplified: take the state on the upwind side;
        unA = U(iL,:,2)./U(iL,:,1);  unB = U(iR,:,2)./U(iR,:,1);
        tie = abs(unA + unB) <= 1e-12*(abs(unA) + abs(unB)) + 1e-14;   % mirrored wall: equal and opposite
        fromL = repmat(unA + unB > 0 & ~tie, 1, 1, 4);  fromR = repmat(unA + unB < 0 & ~tie, 1, 1, 4);
        UB(fromL) = UA(fromL);  UA(fromR) = UB(fromR);
    end
    [Lc, Rc] = euler_eigenvectors(UA, UB, rc.gamma);
    UL = repmat({zeros(N+1, M)}, 1, 4);  UR = UL;
    for w = 1:4
        Ws = zeros(6, (N+1)*M);                 % wave w on the six cells iL-2 .. iL+3
        for s = -2:3
            v = zeros(N+1, M);
            for k = 1:4; v = v + Lc{w,k}.*U(iL+s,:,k); end
            Ws(s+3, :) = v(:)';
        end
        key = sprintf('w%d', w);  if normalIsX; key = ['x' key]; else; key = ['y' key]; end
        wL = reshape(reconstruct(Ws, 3, +1, base, [key 'p']), N+1, M);   % from the left: rows 1-5 around row 3
        wR = reshape(reconstruct(Ws, 4, -1, base, [key 'm']), N+1, M);   % from the right: rows 2-6 around row 4
        for k = 1:4
            UL{k} = UL{k} + Rc{k,w}.*wL;  UR{k} = UR{k} + Rc{k,w}.*wR;
        end
    end
    feqL = feq_from_moments(kt, UL, normalIsX, rc.gamma);   % (N+1)*M x Q
    feqR = feq_from_moments(kt, UR, normalIsX, rc.gamma);
    Fhigh = reshape(0.5*(c' + alpha).*feqL + 0.5*(c' - alpha).*feqR, N+1, M, Q);
    Flow  = zeros(N+1, M, Q);
    for i = 1:Q
        Flow(:, :, i) = 0.5*(c(i) + alpha)*fG(iL, :, i) + 0.5*(c(i) - alpha)*fG(iR, :, i);
    end
end

function [Lc, Rc] = euler_eigenvectors(UA, UB, gamma)
% Left and right eigenvectors of the 2D Euler flux Jacobian along the normal, at the
% arithmetic mean of the two neighbouring cells' velocities and total enthalpy.
% Waves: un - a, entropy, shear, un + a.  Lc{w,k} multiplies U component k for wave w;
% Rc{k,w} rebuilds component k from wave w.
    prim = @(U) deal(U(:,:,2)./U(:,:,1), U(:,:,3)./U(:,:,1), ...
                     (gamma*U(:,:,4) - (gamma-1)*(U(:,:,2).^2 + U(:,:,3).^2)./(2*U(:,:,1)))./U(:,:,1));
    [unA, utA, HA] = prim(UA);  [unB, utB, HB] = prim(UB);   % H = (E + p)/rho
    un = (unA + unB)/2;  ut = (utA + utB)/2;  H = (HA + HB)/2;
    q2 = un.^2 + ut.^2;  a = sqrt((gamma-1)*(H - q2/2));
    b1 = (gamma-1)./a.^2;  b2 = q2.*b1/2;  O = zeros(size(un));  I = ones(size(un));
    Lc = {(b2 + un./a)/2, -(b1.*un + 1./a)/2, -b1.*ut/2, b1/2;
          1 - b2,          b1.*un,             b1.*ut,   -b1;
          -ut,             O,                  I,         O;
          (b2 - un./a)/2, -(b1.*un - 1./a)/2, -b1.*ut/2, b1/2};
    Rc = {I,          I,      O,  I;
          un - a,     un,     O,  un + a;
          ut,         ut,     I,  ut;
          H - un.*a,  q2/2,   ut, H + un.*a};
end

function feq = feq_from_moments(kt, Uc, normalIsX, gamma)
% Equilibrium populations from face moments {rho, rho*un, rho*ut, E}.
    rho = Uc{1}(:);  un = Uc{2}(:)./rho;  ut = Uc{3}(:)./rho;
    T   = (gamma-1)*(Uc{4}(:)./rho - (un.^2 + ut.^2)/2);   % E = rho*(T/(gamma-1) + |u|^2/2)
    if normalIsX; feq = equilibrium(kt, rho, un, ut, T); else; feq = equilibrium(kt, rho, ut, un, T); end
end

function check_eigenvectors(gamma)
% The characteristic projection must be exact: L*R = I at an arbitrary state.
    U = reshape([0.9, 0.9*1.3, 0.9*(-0.4), 0.9*(1.1/(gamma-1) + (1.3^2 + 0.4^2)/2)], 1, 1, 4);
    [Lc, Rc] = euler_eigenvectors(U, U, gamma);
    LR = cellfun(@(x) x, Lc)*cellfun(@(x) x, Rc);
    assert(max(abs(LR - eye(4)), [], 'all') < 1e-12, 'Characteristic eigenvectors are not inverse');
    fprintf('Characteristic eigenvector check passed (L*R = I).\n');
end

function [q, W] = weno5(g, i, d, zType, epsW)
% WENO5 on the same candidates as teno5.  zType = false: Jiang-Shu weights [7],
% d_k/(eps + beta_k)^2 with eps = 1e-6.  zType = true: WENO-Z [8], d_k(1 + tau5/(beta_k + eps)),
% eps = 1e-40.  epsW, if not empty, replaces eps.  Weights vary smoothly with the data;
% no candidate is ever dropped.
    gm2 = g(i - 2*d, :);  gm1 = g(i - d, :);  g0 = g(i, :);  gp1 = g(i + d, :);  gp2 = g(i + 2*d, :);
    q0 = (  -gm1 + 5*g0  + 2*gp1)/6;            % same candidates and optimal weights as teno5
    q1 = ( 2*g0  + 5*gp1 -   gp2)/6;
    q2 = ( 2*gm2 - 7*gm1 + 11*g0)/6;
    b0 = 13/12*(gm1 - 2*g0  + gp1).^2 + 1/4*(gm1 - gp1).^2;
    b1 = 13/12*(g0  - 2*gp1 + gp2).^2 + 1/4*(3*g0 - 4*gp1 + gp2).^2;
    b2 = 13/12*(gm2 - 2*gm1 + g0 ).^2 + 1/4*(gm2 - 4*gm1 + 3*g0).^2;
    if zType
        e = 1e-40;  if ~isempty(epsW); e = epsW; end
        tau5 = abs(b1 - b2);
        a0 = 0.6*(1 + tau5./(b0 + e));  a1 = 0.3*(1 + tau5./(b1 + e));  a2 = 0.1*(1 + tau5./(b2 + e));
    else
        e = 1e-6;   if ~isempty(epsW); e = epsW; end
        a0 = 0.6./(e + b0).^2;  a1 = 0.3./(e + b1).^2;  a2 = 0.1./(e + b2).^2;
    end
    q = (a0.*q0 + a1.*q1 + a2.*q2)./(a0 + a1 + a2);
    if nargout > 1; S = a0 + a1 + a2;  W = {a0./S, a1./S, a2./S}; end
end

function [q, dropped, W] = teno5(g, i, d, CT, smoothCut, epsW)
% TENO5 [2]: value at the face downwind of cells i (d = +1: face i+1/2 from the left;
% d = -1: face i-1/2 from the right).  Three 3-cell candidate stencils; any that is
% not smooth enough is dropped entirely, the rest keep their optimal linear weights.
% smoothCut = true (study variant 'teno5s', not from [2]): instead of the hard
% keep/drop at chi = CT, a candidate's weight ramps smoothly from 0 at chi = CT
% to its full value at chi = 10*CT, so the weights vary continuously with the data.
% epsW, if not empty, replaces the 1e-40 that keeps the ratios finite.
% dropped: true where at least one candidate gets less than its full weight.
    gm2 = g(i - 2*d, :);  gm1 = g(i - d, :);  g0 = g(i, :);  gp1 = g(i + d, :);  gp2 = g(i + 2*d, :);
    q0 = (  -gm1 + 5*g0  + 2*gp1)/6;            % candidate on cells i-1, i, i+1   (weight 0.6)
    q1 = ( 2*g0  + 5*gp1 -   gp2)/6;            % candidate on cells i, i+1, i+2   (weight 0.3)
    q2 = ( 2*gm2 - 7*gm1 + 11*g0)/6;            % candidate on cells i-2, i-1, i   (weight 0.1)
    b0 = 13/12*(gm1 - 2*g0  + gp1).^2 + 1/4*(gm1 - gp1).^2;          % smoothness of each candidate
    b1 = 13/12*(g0  - 2*gp1 + gp2).^2 + 1/4*(3*g0 - 4*gp1 + gp2).^2;
    b2 = 13/12*(gm2 - 2*gm1 + g0 ).^2 + 1/4*(gm2 - 4*gm1 + 3*g0).^2;
    tau5 = abs(b1 - b2);                        % reference smoothness of the whole 5-cell stencil
    e  = 1e-40;  if nargin > 5 && ~isempty(epsW); e = epsW; end
    r0 = 1 + tau5./(b0 + e);                    % large r = smooth candidate (C = 1)
    r1 = 1 + tau5./(b1 + e);
    r2 = 1 + tau5./(b2 + e);
    rMax = max(max(r0, r1), r2);                % normalise first so ^6 cannot overflow
    s0 = (r0./rMax).^6;  s1 = (r1./rMax).^6;  s2 = (r2./rMax).^6;    % q = 6
    S  = s0 + s1 + s2;
    if nargin < 5 || ~smoothCut
        w0 = 0.6*(s0./S >= CT);                 % keep (weight 0.6) or drop (0)
        w1 = 0.3*(s1./S >= CT);
        w2 = 0.1*(s2./S >= CT);
    else
        ramp = @(chi) min(1, max(0, log10(chi/CT)));          % 0 at CT, 1 at 10*CT
        cut  = @(chi) ramp(chi).^2.*(3 - 2*ramp(chi));        % smoothstep: continuous slope too
        w0 = 0.6*cut(s0./S);  w1 = 0.3*cut(s1./S);  w2 = 0.1*cut(s2./S);
    end
    q  = (w0.*q0 + w1.*q1 + w2.*q2)./(w0 + w1 + w2);   % the smoothest candidate is always kept
    if nargout > 1; dropped = w0 < 0.6 | w1 < 0.3 | w2 < 0.1; end
    if nargout > 2; S = w0 + w1 + w2;  W = {w0./S, w1./S, w2./S}; end
end

function drop = stencil_drops(f, bc, kt, rc, region)
% Diagnostic: for every x-face just right of a cell in region, and every
% population, whether TENO discards (or, for 'teno5s', down-weights) a candidate
% when reconstructing g+.  Empty for WENO (which never drops one) and the
% characteristic variants (which do not reconstruct populations).
    if ~any(strcmp(rc.name, {'teno5', 'teno5s'})); drop = []; return; end
    fx = add_ghosts_x(f, bc);
    iL = (4:size(f,1)+3)';                      % each real cell; its right-hand face
    drop = false(numel(iL), size(f,2), 9);
    for i = 1:9
        gPlus = 0.5*(kt.cx(i) + kt.alpha)*fx(:, :, i);
        [~, drop(:, :, i)] = teno5(gPlus, iL, +1, rc.CT, strcmp(rc.name, 'teno5s'), rc.eps);
    end
    drop = drop(repmat(region, 1, 1, 9));
end

function theta = limiter(f, Fhigh, Flow, c, kt, lam4, dim)
% Positivity limiter [3].  The cell update equals the average of four one-face updates,
%   U - lam4*(F_face - Fcell)  on its high side,  U + lam4*(F_face - Fcell)  on its low side,
% where Fcell is the cell's own flux (it cancels in the average).  Each face gets the largest
% theta in [0,1] that keeps both of its one-face updates at positive density and pressure.
    if dim == 2                                 % treat y-faces like x-faces
        f = permute(f, [2 1 3]);  Fhigh = permute(Fhigh, [2 1 3]);  Flow = permute(Flow, [2 1 3]);
    end
    [N, M, Q] = size(f);  K = (N + 1)*M;        % number of faces
    U     = reshape(reshape(f, [], Q)*kt.Mom,       N, M, 4);   % cell moments
    Fcell = reshape(reshape(f, [], Q)*(kt.Mom.*c), N, M, 4);   % cell's own moment flux
    FH = reshape(reshape(Fhigh, [], Q)*kt.Mom, K, 4);          % face moment fluxes
    FL = reshape(reshape(Flow,  [], Q)*kt.Mom, K, 4);
    Ulo = reshape(cat(1, U(1,:,:), U), K, 4);       Flo = reshape(cat(1, Fcell(1,:,:), Fcell), K, 4);   % cell below each face
    Uhi = reshape(cat(1, U, U(end,:,:)), K, 4);     Fhi = reshape(cat(1, Fcell, Fcell(end,:,:)), K, 4); % cell above each face
    hasLo = true(N+1, M);  hasLo(1, :)   = false;  hasLo = hasLo(:);   % boundary faces have one cell
    hasHi = true(N+1, M);  hasHi(end, :) = false;  hasHi = hasHi(:);

    safe = @(F, k) (~hasLo(k) | positive(Ulo(k,:) - lam4*(F - Flo(k,:)))) & ...
                   (~hasHi(k) | positive(Uhi(k,:) + lam4*(F - Fhi(k,:))));
    allFaces = (1:K)';
    assert(all(safe(FL, allFaces)), '1st-order fallback is not positive: reduce CFL');

    theta = ones(K, 1);
    k = find(~safe(FH, allFaces));              % faces where full 5th order would fail
    lo = zeros(numel(k), 1);  hi = ones(numel(k), 1);
    for it = 1:14                               % bisection on theta
        mid = (lo + hi)/2;
        ok  = safe(FL(k,:) + mid.*(FH(k,:) - FL(k,:)), k);
        lo(ok) = mid(ok);  hi(~ok) = mid(~ok);
    end
    theta(k) = lo;
    theta = reshape(theta, N + 1, M);
    if dim == 2; theta = theta.'; end
end

function ok = positive(U)
% Density > 0 and pressure > 0; rows of U are [rho, rho*u, rho*v, E].
    ok = U(:,1) > 1e-10 & (2*U(:,4).*U(:,1) - U(:,2).^2 - U(:,3).^2) > 1e-10*U(:,1);
end

function f = collide(f, kt, dt, tau)
% BGK collision solved exactly: moments are conserved, so feq stays fixed and
% f relaxes as feq + (f - feq)*exp(-dt/tau).  Here dt/tau ~ 100, so f -> feq.
    [Nx, Ny, Q] = size(f);
    fFlat = reshape(f, [], Q);
    [rho, ux, uy, T] = macroscopic(kt, fFlat);
    assert(all(rho > 0) && all(T > 0), 'Negative density or temperature');
    feq = equilibrium(kt, rho, ux, uy, T);
    f = reshape(feq + (fFlat - feq)*exp(-dt/tau), Nx, Ny, Q);
end

function [rho, ux, uy, T] = macroscopic(kt, f)
% Density, velocity and temperature from the populations (rows of f).
    U   = f*kt.Mom;                             % [rho, rho*u, rho*v, E]
    rho = U(:,1);
    ux  = U(:,2)./rho;
    uy  = U(:,3)./rho;
    T   = (2*U(:,4)./rho - ux.^2 - uy.^2)/kt.b; % E = rho*(b*T + |u|^2)/2
end

function angle = fit_shock_angle(p, xc, yc, pMid)
% Shock angle above the wall: straight-line fit to where p crosses pMid in each column.
    xs = [];  ys = [];
    for i = find(xc > 0.3 & xc < 0.95)
        j = find(p(i, :) > pMid, 1, 'last');    % last cell still behind the shock
        if isempty(j) || j == numel(yc); continue; end
        dy = yc(2) - yc(1);
        ys(end+1) = yc(j) + (p(i,j) - pMid)/(p(i,j) - p(i,j+1))*dy;   %#ok<AGROW> linear interpolation
        xs(end+1) = xc(i);                                             %#ok<AGROW>
    end
    coef  = polyfit(xs, ys, 1);
    angle = atand(coef(1));
end

function print_error(name, values, exact)
% Mean and worst error of a quantity over a region.
    fprintf('  %s: mean error %+.2e, max error %.2e  (exact %.6f)\n', ...
            name, mean(values) - exact, max(abs(values - exact)), exact);
end
