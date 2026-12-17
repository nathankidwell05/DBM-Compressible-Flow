function make_final_results(grids, runMissing, outName, settings)
% The final comparison with NASA WIND on identical grids, in final_results/:
%   - our solver on grids A-D with cells matched to WIND's grids of the same letter
%     (gridSet = 'wind' in D2V9_Wedge_Solver.m: rectangular cells, tip and wall on cell faces)
%   - summary.txt and convergence_L2.txt, the same tables as results/
%   - the same figures as figures/: grid_<G>_mach, grid_<G>_cut_x0.80, grid_<G>_error_x0.80,
%     all_grids_*, convergence_L2
% A grid without a saved run in final_results/ is run first (runMissing, default true).
%   make_final_results                   % everything
%   make_final_results('A', true)        % run grid A only (no tables or figures)
%   make_final_results('A', true, 'other', struct('CFL', 0.5))
%                                        % into other/ instead, with solver settings changed
% outName   output folder next to this file (default 'final_results')
% settings  solver settings of Sec. 1 of D2V9_Wedge_Solver.m, merged with gridSet = 'wind'
here = fileparts(mfilename('fullpath'));
if nargin < 3 || isempty(outName); outName = 'final_results'; end
if nargin < 4 || isempty(settings); settings = struct(); end
out  = fullfile(here, outName);
if ~isfolder(out); mkdir(out); end
if nargin < 1 || isempty(grids); grids = 'ABCD'; end
if nargin < 2; runMissing = true; end
runSettings = struct('gridSet', 'wind');
for name = fieldnames(settings)'; runSettings.(name{1}) = settings.(name{1}); end
file = @(g) fullfile(out, ['wedge_' g '.mat']);

for g = grids                                   % the runs: the finalized scheme on WIND's grids
    if ~isfile(file(g)) && runMissing
        logFile = fullfile(out, ['log_' g '.txt']);
        if isfile(logFile); delete(logFile); end
        diary(logFile);
        D2V9_Wedge_Solver(g, runSettings, file(g));
        diary off;
    end
end
if ~strcmp(grids, 'ABCD'); return; end          % tables and figures only for the full set

files = arrayfun(@(g) file(g), 'ABCD', 'UniformOutput', false);
assert(all(isfile(files)), '%s/ needs all four runs', outName);
wedge_summary(files, out, true);
convergence_L2(files, out, out, struct('show', false));
plot_wedge(files, out, struct('show', false));
end
