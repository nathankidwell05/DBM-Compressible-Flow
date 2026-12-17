function dy = cell_height(file, dx)
% Cell height of a saved run of D2V9_Wedge_Solver.m: dy if the run saved it (runs since
% 10 Nov 2026, which may have rectangular cells), else dx (the square cells before).
dy = dx;
if ~isempty(whos('-file', file, 'dy')); dy = getfield(load(file, 'dy'), 'dy'); end
end
