function d = solution_diagnostics(x, rho, u, p, T, exact, x0)
%% Error norms, overshoot and spurious-oscillation measures for one Sod solution %%
% Used for both the new runs and the cached original runs, so every scheme is
% measured the same way.
%
%   L1*, L2*      mean-absolute and RMS errors against the exact solution
%   TpeakExcess   computed peak T minus exact peak T in the wave region
%                 (the same measure as the original report, Section 6.7)
%   rhoRise, pRise  largest increase of rho or p from one cell to the next.
%                 Exact rho and p never increase left to right in Sod, so any
%                 positive value is a spurious oscillation.

    q = {'rho','u','p','T'};  v = {rho, u, p, T};
    for k = 1:4
        e = v{k} - exact.(q{k});
        d.(['L1' q{k}]) = mean(abs(e));             % mean absolute error
        d.(['L2' q{k}]) = sqrt(mean(e.^2));         % root-mean-square error
    end
    wave = x >= x0 - 0.30 & x <= x0 + 0.40;         % same wave window as the original study
    d.TpeakExcess = max(T(wave)) - max(exact.T(wave));
    d.rhoRise = max(0, max(diff(rho)));             % 0 when rho is non-increasing everywhere
    d.pRise   = max(0, max(diff(p)));               % 0 when p is non-increasing everywhere
end
