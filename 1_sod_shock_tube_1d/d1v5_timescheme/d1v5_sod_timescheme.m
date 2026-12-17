function out = d1v5_sod_timescheme(opts)
%% KT-D1V5 Sod shock tube with a selectable time scheme %%
% Function version of ../d1v5/d1v5_sodshock_muscl_MC_RK3.m for the
% time-scheme study. The physics and the spatial scheme (MUSCL, generalized
% minmod, upwind fluxes, transmissive boundaries) are copied unchanged from
% the baseline; only the time integration is selectable.
%
%   out = d1v5_sod_timescheme(struct('Nx',3125,'scheme','rk3_explicit'))
%
% Time schemes (opts.scheme):
%   'rk3_explicit'  the original: SSP-RK3 on transport + collision together,
%                   dt = min(CFL*dx/max|c|, tau/4)
%   'imex_euler'    first-order IMEX: explicit transport, implicit collision
%   'strang_rk3'    exact half-step collision, SSP-RK3 transport, exact half-step collision
%   'imex_ssp2'     IMEX-SSP2(2,2,2) of Pareschi & Russo (2005), implicit collision
%   'imex_ssp2_fast' the same scheme, reusing f^eq from each implicit stage:
%                   2 equilibrium evaluations per step instead of 4
% The last three have no collision time-step limit: dt = CFL*dx/max|c|.
%
% Implicit BGK collision is solved in closed form. Collision conserves
% rho, rho*u and E, so f^eq is fixed during the implicit solve and
%   f = (f* + (a*dt/tau) feq(f*)) / (1 + a*dt/tau).

    %% Options and defaults (defaults reproduce the baseline study settings)
    def = struct('Nx',3125,'scheme','rk3_explicit','CFL',0.025,'tau',5.0e-6, ...
                 'theta',1.20,'limiter',"gminmod",'tEnd',0.15,'quiet',true);
    if nargin < 1; opts = struct(); end
    for k = fieldnames(def)'                                   % fill missing options with defaults
        if ~isfield(opts,k{1}); opts.(k{1}) = def.(k{1}); end
    end
    scheme = char(opts.scheme);

    %% Physical parameters (baseline values)
    gamma = 1.4;                                  % ratio of specific heats
    b = 2/(gamma - 1);                            % internal degrees of freedom, b = 5
    tau = opts.tau;                               % BGK relaxation time
    tEnd = opts.tEnd;                             % final time

    %% Domain and initial conditions (baseline values)
    Nx = opts.Nx;  Lx = 20.0;  dx = Lx/Nx;        % grid
    x = ((1:Nx)' - 0.5)*dx;                       % cell centres
    x0 = 0.5*Lx;                                  % diaphragm
    rhoL = 1.0; uL = 0.0; pL = 1.0;               % left state
    rhoR = 0.125; uR = 0.0; pR = 0.1;             % right state
    rho = rhoR*ones(Nx,1); u = uR*ones(Nx,1); p = pR*ones(Nx,1);
    rho(x < x0) = rhoL; u(x < x0) = uL; p(x < x0) = pL;
    T = p./rho;                                   % p = rho*T

    %% KT-D1V5 velocity set (baseline values)
    v1 = 1.0; v2 = 3.0; eta0 = 1.75;
    c = [-v2, -v1, 0, v1, v2];                    % discrete velocities
    h2 = [0, 0, eta0^2, 0, 0];                    % internal energy, rest population only
    f = build_KT_D1V5_equilibrium(rho,u,T,b,v1,v2,eta0,c); % start at equilibrium
    mass0 = sum(f(:))*dx;                         % initial mass
    energy0 = sum(f*(c.^2 + h2)')*dx/2;           % initial total energy

    %% Time step
    maxSpeed = max(abs(c));
    dt_adv = opts.CFL*dx/maxSpeed;                % transport limit
    if strcmp(scheme,'rk3_explicit')
        dtBase = min(dt_adv,0.25*tau);            % explicit collision limit, as in the baseline
    else
        dtBase = dt_adv;                          % implicit/exact collision: transport limit only
    end

    lim = string(opts.limiter);  th = opts.theta;
    T_  = @(g) transport_rhs(g,c,dx,lim,th);      % transport only: -d(c f)/dx
    C_  = @(g) (build_feq_from_f(g,b,v1,v2,eta0,c,h2) - g)/tau;   % explicit BGK collision
    I_  = @(g,a) implicit_collision(g,a,tau,b,v1,v2,eta0,c,h2);   % solve g_new = g + a*C(g_new)
    E_  = @(g,a) exact_collision(g,a,tau,b,v1,v2,eta0,c,h2);      % exact relaxation over time a
    I2_ = @(g,a) implicit_collision(g,a,tau,b,v1,v2,eta0,c,h2);   % same solve, also returning feq
    bc  = @apply_transmissive_bc;

    %% Time loop
    time = 0.0; step = 0; nFeq = 0;               % nFeq counts equilibrium evaluations
    tStart = tic;
    while time < tEnd
        dt = min(dtBase, tEnd - time);            % land exactly on tEnd
        switch scheme
            case 'rk3_explicit'                   % original SSP-RK3 (Shu & Osher 1988)
                L = @(g) T_(g) + C_(g);
                f1 = bc(f + dt*L(f));
                f2 = bc(0.75*f + 0.25*(f1 + dt*L(f1)));
                f  = bc((1/3)*f + (2/3)*(f2 + dt*L(f2)));
                nFeq = nFeq + 3;
            case 'imex_euler'                     % explicit transport, then implicit collision
                f = bc(I_(f + dt*T_(f), dt));
                nFeq = nFeq + 1;
            case 'strang_rk3'                     % C(dt/2) T_RK3(dt) C(dt/2)
                f  = E_(f, 0.5*dt);
                f1 = bc(f + dt*T_(f));
                f2 = bc(0.75*f + 0.25*(f1 + dt*T_(f1)));
                f  = bc((1/3)*f + (2/3)*(f2 + dt*T_(f2)));
                f  = bc(E_(f, 0.5*dt));
                nFeq = nFeq + 2;
            case 'imex_ssp2'                      % IMEX-SSP2(2,2,2), Pareschi & Russo (2005)
                g  = 1 - 1/sqrt(2);
                Y1 = bc(I_(f, g*dt));
                CY1 = C_(Y1); TY1 = T_(Y1);
                Y2 = bc(I_(f + dt*TY1 + (1-2*g)*dt*CY1, g*dt));
                CY2 = C_(Y2); TY2 = T_(Y2);
                f  = bc(f + 0.5*dt*(TY1 + TY2) + 0.5*dt*(CY1 + CY2));
                nFeq = nFeq + 4;
            case 'imex_ssp2_fast'                 % IMEX-SSP2, f^eq reused from the implicit stages
                g  = 1 - 1/sqrt(2);
                [Y1,fe1] = I2_(f, g*dt);          % fe1 = feq(Y1): the implicit solve keeps the moments
                Y1 = bc(Y1); fe1 = bc(fe1);
                CY1 = (fe1 - Y1)/tau; TY1 = T_(Y1);
                [Y2,fe2] = I2_(f + dt*TY1 + (1-2*g)*dt*CY1, g*dt);
                Y2 = bc(Y2); fe2 = bc(fe2);
                CY2 = (fe2 - Y2)/tau; TY2 = T_(Y2);
                f  = bc(f + 0.5*dt*(TY1 + TY2) + 0.5*dt*(CY1 + CY2));
                nFeq = nFeq + 2;
            otherwise
                error('Unknown scheme "%s"',scheme);
        end
        if ~is_physical_D1V5(f,b,c,h2)
            error('Nonphysical state at step %d (t = %.4e) with scheme %s',step+1,time,scheme);
        end
        time = time + dt;  step = step + 1;
        if ~opts.quiet && mod(step,max(1,round(0.1*tEnd/dtBase))) == 0
            fprintf('  %s Nx=%d: t = %.4f / %.4f, step %d\n',scheme,Nx,time,tEnd,step);
        end
    end
    runTime = toc(tStart);

    %% Results and errors against the exact Sod solution
    [rho,u,T,p] = recover_macros_D1V5(f,b,c,h2);
    exact = sod_exact_solution(x,tEnd,x0,rhoL,uL,pL,rhoR,uR,pR,gamma);
    out = struct('scheme',scheme,'Nx',Nx,'dx',dx,'dt',dtBase,'dtOverTau',dtBase/tau, ...
                 'CFL',opts.CFL,'tau',tau,'steps',step,'nFeq',nFeq,'runTime',runTime, ...
                 'x',x,'rho',rho,'u',u,'p',p,'T',T,'exact',exact);
    d = solution_diagnostics(x,rho,u,p,T,exact,x0); % errors, overshoot, oscillation measures
    for k = fieldnames(d)'; out.(k{1}) = d.(k{1}); end
    out.massError   = (sum(f(:))*dx - mass0)/mass0;               % relative mass change over the run
    out.energyError = (sum(f*(c.^2 + h2)')*dx/2 - energy0)/energy0; % relative energy change over the run
end

%% ========================================================================
%  Time-scheme helpers (new)
%  ========================================================================

function rhs = transport_rhs(f,c,dx,limiterType,limiterTheta)
% Transport part only, -d(c f)/dx, from the baseline MUSCL flux divergence.
    rhs = -build_MUSCL_flux_divergence(f,c,dx,limiterType,false(size(f,1),1),limiterTheta);
end

function feq = build_feq_from_f(f,b,v1,v2,eta0,c,h2)
% Equilibrium of the current populations.
    [rho,u,T] = recover_macros_D1V5(f,b,c,h2);
    feq = build_KT_D1V5_equilibrium(rho,u,T,b,v1,v2,eta0,c);
end

function [g,feq] = implicit_collision(f,a,tau,b,v1,v2,eta0,c,h2)
% Solve g = f + a*(feq(g) - g)/tau. Collision keeps rho, rho*u, E, so feq(g) = feq(f),
% which is also returned so the caller need not recompute it.
    k = a/tau;
    feq = build_feq_from_f(f,b,v1,v2,eta0,c,h2);
    g = (f + k*feq)/(1 + k);
end

function g = exact_collision(f,a,tau,b,v1,v2,eta0,c,h2)
% Exact BGK relaxation over time a: g = feq + (f - feq) exp(-a/tau).
    feq = build_feq_from_f(f,b,v1,v2,eta0,c,h2);
    g = feq + (f - feq)*exp(-a/tau);
end

%% ========================================================================
%  Functions below are copied verbatim from the baseline solver
%  ========================================================================

function fluxDiv = build_MUSCL_flux_divergence(f,c,dx,limiterType,troubledCell,limiterTheta)
    [Nx,Q] = size(f);
    fluxDiv = zeros(Nx,Q);
    for q = 1:Q
        fq = f(:,q);
        sigma = zeros(Nx,1);
        if limiterType == "firstorder"
            sigma(:) = 0.0;
        else
            dL = fq(2:Nx-1) - fq(1:Nx-2);
            dR = fq(3:Nx) - fq(2:Nx-1);
            if limiterType == "mc"
                sigma(2:Nx-1) = MC_limiter_vector(dL,dR);
            elseif limiterType == "gminmod"
                sigma(2:Nx-1) = generalized_minmod_limiter_vector(dL,dR,limiterTheta);
            elseif limiterType == "minmod"
                sigma(2:Nx-1) = minmod_limiter_vector(dL,dR);
            else
                error('Unknown limiter type: %s',char(limiterType));
            end
        end
        Fface = zeros(Nx+1,1);
        interiorFaces = 2:Nx;
        leftCells = 1:Nx-1;
        rightCells = 2:Nx;
        fLeftFace = fq(leftCells) + 0.5*sigma(leftCells);
        fRightFace = fq(rightCells) - 0.5*sigma(rightCells);
        if c(q) > 0
            Fface(interiorFaces) = c(q)*fLeftFace;
        elseif c(q) < 0
            Fface(interiorFaces) = c(q)*fRightFace;
        else
            Fface(interiorFaces) = 0.0;
        end
        Fface(1) = Fface(2);
        Fface(end) = Fface(end-1);
        fluxDiv(:,q) = (Fface(2:end) - Fface(1:end-1))/dx;
    end
end

function feq = build_KT_D1V5_equilibrium(rho,u,T,b,v1,v2,eta0,c)
    Nx = length(rho);
    Q = length(c);
    feq = zeros(Nx,Q);
    u2 = u.^2;
    A_rest = ((b-1)/eta0^2).*T;
    A_slow = (-v2^2 + (((b-1)*v2^2/eta0^2)+1).*T + u2) ./ (2*(v1^2-v2^2));
    A_fast = (-v1^2 + (((b-1)*v1^2/eta0^2)+1).*T + u2) ./ (2*(v2^2-v1^2));
    B_slow = (-v2^2 + (b+2).*T + u2) ./ (2*v1^2*(v1^2-v2^2));
    B_fast = (-v1^2 + (b+2).*T + u2) ./ (2*v2^2*(v2^2-v1^2));
    for q = 1:Q
        if q == 3
            feq(:,q) = rho .* A_rest;
        elseif abs(c(q)) == v1
            feq(:,q) = rho .* (A_slow + B_slow.*u.*c(q));
        else
            feq(:,q) = rho .* (A_fast + B_fast.*u.*c(q));
        end
    end
end

function [rho,u,T,p] = recover_macros_D1V5(f,b,c,h2)
    rho = sum(f,2);
    momentum = f*c';
    u = momentum ./ rho;
    energy = f*(c.^2 + h2)';
    T = (energy ./ rho - u.^2)/b;
    p = rho .* T;
end

function f = apply_transmissive_bc(f)
    f(1,:) = f(2,:);
    f(end,:) = f(end-1,:);
end

function s = MC_limiter_vector(dL,dR)
    a = 2*dL; b = 0.5*(dL+dR); c = 2*dR;
    s = zeros(size(dL));
    positive = (a > 0) & (b > 0) & (c > 0);
    negative = (a < 0) & (b < 0) & (c < 0);
    s(positive) = min([a(positive),b(positive),c(positive)],[],2);
    s(negative) = max([a(negative),b(negative),c(negative)],[],2);
end

function s = minmod_limiter_vector(dL,dR)
    s = zeros(size(dL));
    positive = (dL > 0) & (dR > 0);
    negative = (dL < 0) & (dR < 0);
    s(positive) = min(dL(positive),dR(positive));
    s(negative) = max(dL(negative),dR(negative));
end

function s = generalized_minmod_limiter_vector(dL,dR,theta)
    if theta < 1.0 || theta > 2.0
        error('limiterTheta must remain between 1.0 and 2.0');
    end
    leftCandidate = theta*dL;
    centerCandidate = 0.5*(dL+dR);
    rightCandidate = theta*dR;
    s = zeros(size(dL));
    allPositive = leftCandidate > 0 & centerCandidate > 0 & rightCandidate > 0;
    allNegative = leftCandidate < 0 & centerCandidate < 0 & rightCandidate < 0;
    s(allPositive) = min([leftCandidate(allPositive), ...
        centerCandidate(allPositive),rightCandidate(allPositive)],[],2);
    s(allNegative) = max([leftCandidate(allNegative), ...
        centerCandidate(allNegative),rightCandidate(allNegative)],[],2);
end

function ok = is_physical_D1V5(f,b,c,h2)
    [rho,~,T,~] = recover_macros_D1V5(f,b,c,h2);
    ok = all(isfinite(rho(:))) && all(isfinite(T(:))) && all(rho(:) > 0) && all(T(:) > 0);
end

function exact = sod_exact_solution(x,t,x0,rhoL,uL,pL,rhoR,uR,pR,gamma)
    aL = sqrt(gamma*pL/rhoL);
    aR = sqrt(gamma*pR/rhoR);
    pStar = max(0.5*(pL+pR),1e-10);
    for iter = 1:50
        [fL,dfL] = pressure_function(pStar,rhoL,pL,aL,gamma);
        [fR,dfR] = pressure_function(pStar,rhoR,pR,aR,gamma);
        pNew = pStar - (fL + fR + uR - uL)/(dfL + dfR);
        pNew = max(pNew,1e-10);
        if abs(pNew-pStar)/(pNew+pStar) < 1e-10
            pStar = pNew;
            break;
        end
        pStar = pNew;
    end
    [fL,~] = pressure_function(pStar,rhoL,pL,aL,gamma);
    [fR,~] = pressure_function(pStar,rhoR,pR,aR,gamma);
    uStar = 0.5*(uL + uR + fR - fL);
    xiAll = (x - x0)/t;
    rhoExact = zeros(size(x)); uExact = zeros(size(x)); pExact = zeros(size(x));
    for k = 1:length(x)
        xi = xiAll(k);
        if xi <= uStar
            if pStar > pL
                SL = uL - aL*sqrt((gamma+1)/(2*gamma)*pStar/pL + (gamma-1)/(2*gamma));
                if xi <= SL
                    rhoExact(k) = rhoL; uExact(k) = uL; pExact(k) = pL;
                else
                    rhoExact(k) = rhoL*((pStar/pL + (gamma-1)/(gamma+1))/((gamma-1)/(gamma+1)*pStar/pL + 1));
                    uExact(k) = uStar; pExact(k) = pStar;
                end
            else
                aStarL = aL*(pStar/pL)^((gamma-1)/(2*gamma));
                SHL = uL - aL;
                STL = uStar - aStarL;
                if xi <= SHL
                    rhoExact(k) = rhoL; uExact(k) = uL; pExact(k) = pL;
                elseif xi > STL
                    rhoExact(k) = rhoL*(pStar/pL)^(1/gamma); uExact(k) = uStar; pExact(k) = pStar;
                else
                    uFan = 2/(gamma+1)*(aL + 0.5*(gamma-1)*uL + xi);
                    aFan = 2/(gamma+1)*(aL + 0.5*(gamma-1)*(uL - xi));
                    rhoExact(k) = rhoL*(aFan/aL)^(2/(gamma-1));
                    uExact(k) = uFan;
                    pExact(k) = pL*(aFan/aL)^(2*gamma/(gamma-1));
                end
            end
        else
            if pStar > pR
                SR = uR + aR*sqrt((gamma+1)/(2*gamma)*pStar/pR + (gamma-1)/(2*gamma));
                if xi >= SR
                    rhoExact(k) = rhoR; uExact(k) = uR; pExact(k) = pR;
                else
                    rhoExact(k) = rhoR*((pStar/pR + (gamma-1)/(gamma+1))/((gamma-1)/(gamma+1)*pStar/pR + 1));
                    uExact(k) = uStar; pExact(k) = pStar;
                end
            else
                aStarR = aR*(pStar/pR)^((gamma-1)/(2*gamma));
                SHR = uR + aR;
                STR = uStar + aStarR;
                if xi >= SHR
                    rhoExact(k) = rhoR; uExact(k) = uR; pExact(k) = pR;
                elseif xi <= STR
                    rhoExact(k) = rhoR*(pStar/pR)^(1/gamma); uExact(k) = uStar; pExact(k) = pStar;
                else
                    uFan = 2/(gamma+1)*(-aR + 0.5*(gamma-1)*uR + xi);
                    aFan = 2/(gamma+1)*(aR - 0.5*(gamma-1)*(uR - xi));
                    rhoExact(k) = rhoR*(aFan/aR)^(2/(gamma-1));
                    uExact(k) = uFan;
                    pExact(k) = pR*(aFan/aR)^(2*gamma/(gamma-1));
                end
            end
        end
    end
    exact.rho = rhoExact; exact.u = uExact; exact.p = pExact;
    exact.T = pExact ./ rhoExact;
end

function [f,df] = pressure_function(p,rhoK,pK,aK,gamma)
    if p > pK
        AK = 2/((gamma+1)*rhoK);
        BK = (gamma-1)/(gamma+1)*pK;
        f = (p-pK)*sqrt(AK/(p+BK));
        df = sqrt(AK/(p+BK))*(1 - 0.5*(p-pK)/(p+BK));
    else
        f = 2*aK/(gamma-1)*((p/pK)^((gamma-1)/(2*gamma)) - 1);
        df = (1/(rhoK*aK))*(p/pK)^(-(gamma+1)/(2*gamma));
    end
end
