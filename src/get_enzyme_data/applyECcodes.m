function ecModel = applyECcodes(ecModel, varargin)
% applyECcodes  Copy EC numbers from ecModel.ec.eccodes to ecModel.eccodes.
%
% Copies the EC numbers stored in the ecModel.ec structure across to the
% top-level ecModel.eccodes field. In a light ecModel, the ecModel.ec.rxns
% entries of the isozymes of one reaction (such as 001_R1 and 002_R1) are
% copied to that reaction (R1) as the union of their EC numbers.
%
% Parameters
% ----------
% ecModel : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% overwrite : logical
%     whether existing (non-empty) ecModel.eccodes entries should be
%     overwritten by a non-empty ecModel.ec.eccodes entry. Empty
%     ecModel.eccodes entries are always overwritten if possible (default
%     false). An empty ecModel.ec.eccodes source entry is never copied, so
%     it can never erase an existing annotation.
%
% Returns
% -------
% ecModel : struct
%     ecModel with populated model.eccodes.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     ecModel = applyECcodes(ecModel, true);
%     ecModel = applyECcodes(ecModel, 'overwrite', true);

p = parseRAVENargs(varargin, { ...
    'overwrite', false});
overwrite = p.overwrite;

if ~isfield(ecModel.ec,'eccodes')
    error('ecModel.ec.eccodes does not exist')
end

ecRxns  = ecModel.ec.rxns;
ecCodes = ecModel.ec.eccodes;
if isfield(ecModel.ec,'geckoLight') && ecModel.ec.geckoLight
    ecRxns = extractAfter(ecRxns,4);
    [ecRxns,~,ic] = unique(ecRxns,'stable');
    joined = cell(numel(ecRxns),1);
    for k = 1:numel(ecRxns)
        tokens = strsplit(strjoin(ecCodes(ic == k),';'),';');
        tokens = unique(tokens(~cellfun(@isempty,tokens)),'stable');
        joined{k} = strjoin(tokens,';');
    end
    ecCodes = joined;
end
[a,b] = ismember(ecModel.rxns,ecRxns);
if ~isfield(ecModel,'eccodes')
    ecModel.eccodes = cell(numel(ecModel.rxns),1);
end

if overwrite
    % Never overwrite an existing eccodes entry with an empty source: an
    % unset ec.eccodes value means "no info to copy", not "clear the
    % annotation".
    nonEmptySource = false(size(a));
    nonEmptySource(a) = ~cellfun(@isempty, ecCodes(b(a)));
    a = a & nonEmptySource;
    ecModel.eccodes(a) = ecCodes(b(a));
else % Only replace emptyEcCodes
    emptyEcCodes = cellfun(@isempty, ecModel.eccodes);
    a = a & emptyEcCodes;
    ecModel.eccodes(a) = ecCodes(b(a));
end
end
