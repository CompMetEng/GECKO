function ecRxns = ecRxnsToLogical(model, ecRxns, given, errorId)
% ecRxnsToLogical  The ecRxns option of the kcat gathering as a logical vector.
%
% The functions that gather kcats for part of model.ec.rxns take the subset
% as a logical vector, as indices or as names. An ecRxns that is not given
% stays empty, which the caller reads as all reactions. An ecRxns that is
% given and selects no reaction, such as [] or a logical vector without a
% true entry, raises errorId.
%
% Parameters
% ----------
% model : struct
%     an ecModel, with the model.ec structure.
% ecRxns : logical, double or cell
%     the subset, as a logical vector over model.ec.rxns, as indices or as
%     names of model.ec.rxns. A reaction named more than once is one entry.
% given : logical
%     whether the caller was given ecRxns.
% errorId : char
%     identifier of the errors raised here, as '<functionName>:ecRxns'.
%
% Returns
% -------
% ecRxns : logical
%     a logical vector over model.ec.rxns, or empty when ecRxns was not
%     given.
%
% Examples
% --------
%     given = ismember('ecRxns', varargin(1:2:end));
%     ecRxns = ecRxnsToLogical(model, ecRxns, given, 'kcatsFromECTree:ecRxns');
%
% See also
% --------
% kcatsFromECTree, kcatsFromDLKcat, kcatsFromOKP

noSelection = 'ecRxns selects no reaction; leave it out to gather kcats for all reactions.';
if isempty(ecRxns)
    if given
        error(errorId, noSelection)
    end
    return
end
if islogical(ecRxns)
    if numel(ecRxns) ~= numel(model.ec.rxns)
        error(errorId, 'A logical ecRxns needs %d entries, one per row of model.ec.rxns.', ...
            numel(model.ec.rxns))
    end
    if ~any(ecRxns)
        error(errorId, noSelection)
    end
    ecRxns = ecRxns(:);
    return
end
selected = false(numel(model.ec.rxns), 1);
if isnumeric(ecRxns)
    if any(ecRxns < 1 | ecRxns > numel(selected) | ecRxns ~= round(ecRxns))
        error(errorId, 'ecRxns has an index outside model.ec.rxns (%d rows).', numel(selected))
    end
    selected(ecRxns) = true;
else
    names = cellstr(ecRxns);
    missing = setdiff(names, model.ec.rxns);
    if ~isempty(missing)
        error(errorId, 'Not in model.ec.rxns: %s.', strjoin(missing, ', '))
    end
    selected(ismember(model.ec.rxns, names)) = true;
end
ecRxns = selected;
end
