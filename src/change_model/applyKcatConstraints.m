function model = applyKcatConstraints(model,varargin)
% applyKcatConstraints  Apply kcat-derived enzyme constraints to an ecModel.
%
% Existing enzyme constraints are first removed (unless updateRxns is
% provided), and new constraints are defined based on the content of
% model.ec.kcat. When every kcat is 0, the existing constraints are removed
% and no new ones are written. An enzyme without a molecular weight (NaN in
% model.ec.mw) gives a warning and is left out of the cost of its reactions;
% the other enzymes of those reactions keep their constraint.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
%
% Name-Value Arguments
% --------------------
% updateRxns : logical or double or cell or char or string
%     if not all enzyme constraints should be updated, this can be given as
%     either a logical vector of length model.ec.rxns, a vector of
%     model.ec.rxns indices, or a (cell array of) string(s) with
%     model.ec.rxns identifiers. For light models, a (cell array of) string(s)
%     may hold reaction identifiers of model.rxns or of model.ec.rxns (with
%     the ###_ prefix); a reaction is then updated as a whole, with all its
%     isozymes. An identifier that is in both or in neither raises the
%     error applyKcatConstraints:ambiguousReaction or
%     applyKcatConstraints:unknownReaction. A logical vector or indices
%     refer to model.rxns for light models. For full models, an identifier
%     that is not in model.ec.rxns raises the error
%     applyKcatConstraints:unknownReaction.
%
% Returns
% -------
% model : struct
%     ecModel where reactions are constrained by enzyme usage if a kcat
%     value was provided for the reaction-enzyme pair in model.ec.kcat.
%
% Examples
% --------
%     % optional arguments may be given positionally or as name-value pairs:
%     model = applyKcatConstraints(model, updateRxns);
%     model = applyKcatConstraints(model, 'updateRxns', updateRxns);
%
% See also
% --------
% makeEcModel, fillKcatsFromIsozymes, setKcatForReactions

p = parseRAVENargs(varargin, { ...
    'updateRxns', []});
updateRxns = p.updateRxns;

%these lines are for the updateRxns handling below only
if (model.ec.geckoLight)
    rxns = model.rxns;
else
    rxns = model.ec.rxns;
end

if isempty(updateRxns)
    updateRxns = true(numel(rxns),1);
elseif isnumeric(updateRxns)
    updateRxnsLog = false(numel(rxns),1);
    updateRxnsLog(updateRxns) = true;
    updateRxns = updateRxnsLog;
elseif iscellstr(updateRxns) || ischar(updateRxns) || isstring(updateRxns)
    updateRxnsIds = convertCharArray(updateRxns);
    updateRxnsIds = updateRxnsIds(:);
    if ~model.ec.geckoLight && ~all(ismember(updateRxnsIds,model.ec.rxns))
        error('applyKcatConstraints:unknownReaction', ...
            'The identifiers %s are not in model.ec.rxns.', ...
            strjoin(updateRxnsIds(~ismember(updateRxnsIds,model.ec.rxns)),', '))
    end
    if model.ec.geckoLight
        isCobra = ismember(updateRxnsIds,model.rxns);
        isEc    = ismember(updateRxnsIds,model.ec.rxns);
        if any(isCobra & isEc)
            error('applyKcatConstraints:ambiguousReaction', ...
                'The identifiers %s are in both model.rxns and model.ec.rxns.', ...
                strjoin(updateRxnsIds(isCobra & isEc),', '))
        end
        if any(~isCobra & ~isEc)
            error('applyKcatConstraints:unknownReaction', ...
                'The identifiers %s are in neither model.rxns nor model.ec.rxns.', ...
                strjoin(updateRxnsIds(~isCobra & ~isEc),', '))
        end
        updateRxnsIds = [updateRxnsIds(isCobra); extractAfter(updateRxnsIds(isEc),4)];
        updateRxnsIds = updateRxnsIds(:);
    end
    updateRxns = ismember(rxns,updateRxnsIds);
end
 
if isempty(find(updateRxns, 1)) || isempty(updateRxns)
     error('No reaction to update or updateRxns is logical but without any true value')
end

if ~isfield(model,'ec')
    error(['No model.ec structure could be found: the provided model is'...
           ' not a valid GECKO3 ecModel. First run makeEcModel(model).'])
end
if all(model.ec.kcat==0)
    % The existing enzyme constraints of the selected reactions are still
    % cleared below, and no new ones are written.
    printOrange('WARNING: No kcat values are provided in model.ec.kcat, existing enzyme constraints are cleared and no new ones are written.\n');
end

%An enzyme without molecular weight is left out of the cost
enzMW = model.ec.mw;
noMW  = isnan(enzMW);
if any(noMW)
    usedNoMW = noMW(:) & full(any(model.ec.rxnEnzMat ~= 0,1)).';
    if any(usedNoMW)
        printOrange(['WARNING: ' num2str(sum(usedNoMW)) ' enzyme(s) have no molecular weight ' ...
            'and are left out of the cost of their reactions: ' ...
            strjoin(model.ec.enzymes(find(usedNoMW,10)),', ') '\n']);
    end
    enzMW(noMW) = 0;
end

%Clear existing incorporation of enzyme usage
if ~model.ec.geckoLight
    protMetIdx = startsWith(model.mets,'prot_') & ~strcmp(model.mets,'prot_pool');
    metabolRxn = unique(model.ec.rxns(updateRxns));
    metabolRxn = ismember(model.rxns,metabolRxn);
    model.S(protMetIdx,metabolRxn) = 0;
end %no clearing needed for GECKO Light, will be overwritten below
%For normal GECKO formulation (full model), where each enzyme is explicitly considered
if ~model.ec.geckoLight 
    %Column 1 = rxn idx; 2 = enzyme idx; 3 = subunit copies; 4 = kcat; 5 = MW
    newKcats=zeros(numel(updateRxns)*10,5);
    updateRxns=find(updateRxns);
    kcatFirst=0;
    for i=1:numel(updateRxns)
        j=updateRxns(i);
        if model.ec.kcat(j) ~= 0
            enzymes   = find(model.ec.rxnEnzMat(j,:));
            kcatLast  = kcatFirst+numel(enzymes);
            kcatFirst = kcatFirst+1;
            newKcats(kcatFirst:kcatLast,1) = j;
            newKcats(kcatFirst:kcatLast,2) = enzymes;
            newKcats(kcatFirst:kcatLast,3) = model.ec.rxnEnzMat(j,enzymes);
            newKcats(kcatFirst:kcatLast,4) = model.ec.kcat(j);
            newKcats(kcatFirst:kcatLast,5) = enzMW(enzymes);
            kcatFirst = kcatLast;
        end
    end
    if exist('kcatLast','var') % If it does not, then no kcats are found
        newKcats(kcatLast+1:end,:)=[];

        sel = newKcats(:,4) > 0; %Only apply to non-zero kcat
        newKcats(sel,4) = newKcats(sel,4) * 3600; %per second -> per hour
        newKcats(sel,4) = newKcats(sel,5) ./ newKcats(sel,4); %MW/kcat
        newKcats(sel,4) = newKcats(sel,3) .* newKcats(sel,4); %Multicopy subunits.
        newKcats(~sel,4) = 0; %Results in zero-cost

        %Replace rxns and enzymes with their location in model
        [~,newKcats(:,1)] = ismember(model.ec.rxns(newKcats(:,1)),model.rxns);
        [~,newKcats(:,2)] = ismember(strcat('prot_',model.ec.enzymes(newKcats(:,2))),model.mets);
        linearIndices     = sub2ind(size(model.S),newKcats(:,2),newKcats(:,1));
        %Two enzyme rows can map to the same prot_<accession> metabolite (distinct
        %genes sharing one UniProt entry), giving a repeated linear index here. A
        %plain indexed assignment on a repeated index keeps only the last value
        %written, silently dropping the other enzyme's contribution instead of
        %adding it, so accumulate per unique index instead.
        [uniqueIndices,~,linearIndicesToUnique] = unique(linearIndices);
        summedValues = accumarray(linearIndicesToUnique,-newKcats(:,4));
        model.S(uniqueIndices) = summedValues; %Substrate = negative
    end
else %GECKO light formulation, where prot_pool represents all usages
    prot_pool_idx = find(ismember(model.mets,'prot_pool'));
    %first remove the prefix of all rxns
    modRxns     = extractAfter(model.ec.rxns,4);
    % Map ec-reactions to model.rxns
    [hasEc,~]   = ismember(model.rxns,modRxns);
    hasEc       = find(hasEc & updateRxns);
    [~,rxnIdx]   = ismember(modRxns,model.rxns);
    for i = 1:numel(hasEc)
        % Get all isozymes per reaction
        ecIdx = find(rxnIdx == hasEc(i));
        % ecIdx = strcmp(model.rxns(hasEc(i)),modRxns);
        % Multiply enzymes with their MW (they are then automatically
        % summed per reaction), and divide by their kcat, to get a vector
        % of MW/kcat values.
        MWkcat = (model.ec.rxnEnzMat(ecIdx,:) * enzMW) ./ model.ec.kcat(ecIdx);
        % If kcat was zero, MWkcat is Inf (or NaN without enzymes). An
        % isozyme row without any enzyme has MWkcat zero. Drop those
        % isozymes *before* selecting the cheapest one: including them in
        % the min() below would let an isozyme with no kcat or no enzyme
        % always be selected over a real kcat on another isozyme of the same reaction.
        % A row with a kcat that is not positive or an enzyme mass that is not
        % positive has no usable cost either.
        hasEnzyme = full(sum(model.ec.rxnEnzMat(ecIdx,:) ~= 0,2)) > 0;
        enzMass   = full(model.ec.rxnEnzMat(ecIdx,:) * enzMW);
        validKcat = ~isinf(MWkcat) & ~isnan(MWkcat) & hasEnzyme & ...
            model.ec.kcat(ecIdx) > 0 & enzMass > 0;
        if any(validKcat)
            % Select the lowest MW/kcat (= most efficient), and convert to /hour
            model.S(prot_pool_idx, hasEc(i)) = -min(MWkcat(validKcat)/3600);
        else
            % No isozyme of this reaction has a usable kcat; leave it
            % unconstrained by enzyme usage.
            model.S(prot_pool_idx, hasEc(i)) = 0;
        end
    end
end
end
