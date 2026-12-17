function T = run_timescheme_study(schemes, cflValues, NxValues, tag)
%% Accuracy and cost of each time scheme against the original solver %%
% Runs d1v5_sod_timescheme for every scheme, CFL and grid, and compares
% each run with the cached original runs (SSP-RK3, dt = tau/4) in
% ../d1v5/results/runs/. Writes results/timescheme_<tag>.csv.
%
%   T = run_timescheme_study({'imex_ssp2'}, 0.5, [3125 6250], 'test');
%
% Timing uses one computational thread so it matches the single-core
% timings in the original report.

    if nargin < 1 || isempty(schemes);   schemes = {'imex_euler','strang_rk3','imex_ssp2'}; end
    if nargin < 2 || isempty(cflValues); cflValues = 0.5; end
    if nargin < 3 || isempty(NxValues);  NxValues = [3125 6250 12500 25000 50000]; end
    if nargin < 4 || isempty(tag);       tag = 'study'; end

    maxNumCompThreads(1);                                   % single-core timing, as in the report
    here = fileparts(mfilename('fullpath'));
    cacheDir = fullfile(here,'..','d1v5','results','runs'); % original-solver results
    rows = {};

    for Nx = NxValues
        ref = load_reference(cacheDir, Nx);                 % original solver on this grid
        rows(end+1,:) = make_row('original rk3_explicit', 0.025, ref, ref); %#ok<AGROW>
        for s = schemes
            for cfl = cflValues
                o = d1v5_sod_timescheme(struct('Nx',Nx,'scheme',s{1},'CFL',cfl));
                rows(end+1,:) = make_row(s{1}, cfl, o, ref); %#ok<AGROW>
                fprintf('%-22s Nx %6d CFL %.2f: %7d steps %8.2f s  L1rho %.3e (x%.3f)  L2rho %.3e (x%.3f)  speed-up %6.0fx\n', ...
                    s{1}, Nx, cfl, o.steps, o.runTime, o.L1rho, o.L1rho/ref.L1rho, ...
                    o.L2rho, o.L2rho/ref.L2rho, ref.runTime/o.runTime);
            end
        end
    end

    names = {'scheme','CFL','Nx','steps','dt','runTime_s','speedup', ...
             'L1rho','L1u','L1p','L1T','L2rho','L2u','L2p','L2T', ...
             'L1rho_ratio','L2rho_ratio','maxdiff_rho_vs_original','massError','energyError', ...
             'TpeakExcess','rhoRise','pRise','nFeq'};
    T = cell2table(rows,'VariableNames',names);
    outFile = fullfile(here,'results',['timescheme_' tag '.csv']);
    writetable(T, outFile);
    fprintf('Wrote %s\n', outFile);
end

function ref = load_reference(cacheDir, Nx)
% Cached original run, with its errors computed the same way as the new runs.
    S = load(fullfile(cacheDir, sprintf('d1v5_gminmod_theta1p20_tau5e-06_CFL0p025_Nx%d.mat', Nx)));
    r = S.runData;
    ref = struct('Nx',Nx,'steps',r.steps,'dt',r.dtBase,'runTime',r.runTime,'rho',r.rho, ...
                 'massError',NaN,'energyError',NaN,'nFeq',3*r.steps);
    d = solution_diagnostics(r.x,r.rho,r.u,r.p,r.T,r.exact,r.x0);   % same measures as new runs
    for k = fieldnames(d)'; ref.(k{1}) = d.(k{1}); end
end

function row = make_row(name, cfl, o, ref)
    row = {name, cfl, o.Nx, o.steps, o.dt, o.runTime, ref.runTime/o.runTime, ...
           o.L1rho, o.L1u, o.L1p, o.L1T, o.L2rho, o.L2u, o.L2p, o.L2T, ...
           o.L1rho/ref.L1rho, o.L2rho/ref.L2rho, max(abs(o.rho - ref.rho)), ...
           o.massError, o.energyError, o.TpeakExcess, o.rhoRise, o.pRise, o.nFeq};
end
