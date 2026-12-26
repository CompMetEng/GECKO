function warnOnGlpk(callerName)
% warnOnGlpk  Warn when the RAVEN solver is GLPK.
%
% Genome-scale ecModel LPs can fail or give wrong results with GLPK. The
% warning has the identifier GECKO:glpkSolver; warning('off','GECKO:glpkSolver')
% selects GLPK without the warning.
%
% Input:
%   callerName  name of the function that runs the LPs (char)
%
% Usage:
%   warnOnGlpk(callerName)

global RAVENSOLVER
solver = RAVENSOLVER;
if isempty(solver) && ispref('RAVEN','solver')
    solver = getpref('RAVEN','solver');
end
if ischar(solver) && strcmpi(solver,'glpk')
    warning('GECKO:glpkSolver', ['%s runs on the GLPK solver, which can fail or give wrong results on ' ...
        'genome-scale models. Select another solver, such as Gurobi, with setRavenSolver, or turn this warning off with ' ...
        'warning(''off'',''GECKO:glpkSolver'') to use GLPK.'], callerName);
end
end
