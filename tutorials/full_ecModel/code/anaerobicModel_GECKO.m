function model = anaerobicModel_GECKO(model)
% anaerobicModel_GECKO  Constrain a yeast-GEM ecModel to anaerobic conditions.
%
% Applies data/conditions/anaerobic.yml of this tutorial with RAVEN's
% applyCondition. The file is the anaerobic environment of yeast-GEM: heme a
% leaves the cofactor pseudoreaction, FADH2 from disulphide bond formation is
% added to the biomass pseudoreaction, the uptake of O2 is blocked, the uptake
% of sterols, fatty acids and vitamins is allowed, and MDH2 (r_0714) and IDP2
% (r_0659) are blocked in both directions. The file gives the references.
%
% Parameters
% ----------
% model : struct
%     yeast-GEM or an ecModel made from it, with aerobic conditions.
%
% Returns
% -------
% model : struct
%     the model with anaerobic conditions.
%
% Examples
% --------
%     ecModel = anaerobicModel_GECKO(ecModel);
%
% See also
% --------
% applyCondition

persistent condition
if isempty(condition)
    condition = parseYAML(fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'data', 'conditions', 'anaerobic.yml'));
end
model = applyCondition(model, condition);
end
