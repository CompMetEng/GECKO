function [model, sigma] = sigmaFitter(model, varargin)
% sigmaFitter  Fit the average enzyme saturation factor of an ecModel.
%
% Scans candidate sigma-factors from 0.01 to 1 in steps of 0.01 and selects the
% one whose simulated growth rate best matches the provided experimental
% growth rate, then applies it to the model's protein pool constraint.
%
% The growth rate of a sigma is the objective value of the model, so sigma is
% fitted to the objective of the model and not to the growth reaction of the
% model adapter. The bounds of the objective reaction are opened to [0, 1000]
% before the scan and stay so in the returned model.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% growthRate : double
%     growth rate that should be reached (default: read from the model
%     adapter). A growth rate that is not positive raises the error
%     sigmaFitter:growthRate.
% Ptot : double
%     total cellular protein content in g/gDCW (default: read from the model
%     adapter; if not specified there, 0.5 g/gDCW is assumed).
% f : double
%     estimated fraction of enzymes in the model (default: read from the
%     model adapter; if not specified there, 0.5 is assumed).
% makePlot : logical
%     whether a plot should be made (default true).
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
%
% Returns
% -------
% model : struct
%     ecModel with protein pool exchange upper bound adapted to the optimal
%     sigma-factor, and the bounds of the objective reaction set to [0, 1000].
% sigma : double
%     optimal sigma-factor.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     [model, sigma] = sigmaFitter(model);
%     [model, sigma] = sigmaFitter(model, 'makePlot', false);
%     [model, sigma] = sigmaFitter(model, growthRate, Ptot, f, makePlot, modelAdapter);

warnOnGlpk('sigmaFitter');
p = parseRAVENargs(varargin, { ...
    'growthRate',   []; ...
    'Ptot',         []; ...
    'f',            []; ...
    'makePlot',     true; ...
    'modelAdapter', []});
growthRate   = p.growthRate;
Ptot         = p.Ptot;
f            = p.f;
makePlot     = p.makePlot;
modelAdapter = p.modelAdapter;

if isempty(modelAdapter)
    modelAdapter = ModelAdapterManager.getDefault();
    if isempty(modelAdapter)
        error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
    end
end

if isempty(makePlot)
    makePlot = true;
end
if isempty(f)
    f = modelAdapter.getParameters().f;
end
if isempty(Ptot)
    Ptot = modelAdapter.getParameters().Ptot;
end
if isempty(growthRate)
    params = modelAdapter.getParameters();
    if ~isfield(params, 'gR_exp') || isempty(params.gR_exp)
        error('GECKO:grExpNotSet', 'gr_exp is not set in model_adapter.toml')
    end
    growthRate = params.gR_exp;
end
if ~(growthRate > 0)
    error('sigmaFitter:growthRate', 'The growth rate to fit sigma to must be positive, not %g.', growthRate)
end

objValues = [];
errors    = [];
sigParam  = [];
objPos    = find(model.c);
%Relax bounds for the objective function
model.lb(objPos) = 0;
model.ub(objPos) = 1000;
hsSol=[];
for i=1:100
    %Constrains the ecModel with the i-th sigma factor
    sigma = i/100;
    model = setProtPoolSize(model, Ptot, f, sigma, modelAdapter);
    [solution, hsSol]  = solveLP(model,0,[],hsSol);
    if isempty(solution.x)
        objValue = 0;
    else
        objValue = solution.f;
    end
    objValues = [objValues; objValue];
    errors    = [errors; abs(((growthRate-objValue)/growthRate)*100)];
    sigParam  = [sigParam; sigma];
end
% Growth that is flat from some sigma on (a target above what the model can
% reach) is returned by the solver with rounding noise. The smallest sigma
% whose growth is within 1e-9 (relative) of the best growth is chosen, so the
% result is the start of the plateau on every solver. The tolerance is
% expressed on the percent error.
[minError, minIndx] = min(errors);
errTol    = 1e-9*100*abs(objValues(minIndx))/abs(growthRate);
minIndx   = find(errors <= minError + errTol, 1);
sigma     = sigParam(minIndx);
% The loop leaves the protein pool sized for the last sigma tried (1), so
% the selected sigma is applied to the returned model.
model = setProtPoolSize(model, Ptot, f, sigma, modelAdapter);
if makePlot
    figure
    plot(sigParam,errors,'LineWidth',5)
    title('Sigma fitting')
    xlabel('Average enzyme saturation [-]')
    ylabel('Absolute relative error [%]')
end
end
