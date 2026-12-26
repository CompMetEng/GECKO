function dnf = gprToDnf(rule)
% gprToDnf  Expand a gene rule into disjunctive normal form.
%
% Parameters
% ----------
% rule : char
%     a gene rule with 'and', 'or' (case insensitive) and brackets.
%
% Returns
% -------
% dnf : cell
%     a cell array with one cell per isozyme (AND-clause), each holding the
%     gene ids that are ANDed in it, in the order of the rule. Gene ids are
%     whole words, so an id that contains 'or' or 'and' is kept intact. An
%     empty rule gives an empty cell array. A rule that cannot be parsed is
%     an error.
%
% Examples
% --------
%     dnf = gprToDnf('G1 and (G2 or G3)');
%     % dnf = {{'G1','G2'}, {'G1','G3'}}
%
% See also
% --------
% makeEcModel, addNewRxnsToEC, getSubsetEcModel

tokens = regexp(rule,'\(|\)|[^\s()]+','match');
isOperator = strcmpi(tokens,'and') | strcmpi(tokens,'or');
tokens(isOperator) = lower(tokens(isOperator)); % Operators are case insensitive
if isempty(tokens)
    dnf = {};
    return
end
[dnf,pos] = parseOr(tokens,1,rule);
if pos <= numel(tokens)
    error('Cannot parse the gene rule "%s"',rule)
end
end

function [dnf,pos] = parseOr(tokens,pos,rule)
[dnf,pos] = parseAnd(tokens,pos,rule);
while pos <= numel(tokens) && strcmp(tokens{pos},'or')
    [rhs,pos] = parseAnd(tokens,pos+1,rule);
    dnf = [dnf,rhs];
end
end

function [dnf,pos] = parseAnd(tokens,pos,rule)
[dnf,pos] = parseAtom(tokens,pos,rule);
while pos <= numel(tokens) && strcmp(tokens{pos},'and')
    [rhs,pos] = parseAtom(tokens,pos+1,rule);
    product = cell(1,0);
    for a = 1:numel(dnf)
        for b = 1:numel(rhs)
            product{end+1} = [dnf{a},rhs{b}]; %#ok<AGROW>
        end
    end
    dnf = product;
end
end

function [dnf,pos] = parseAtom(tokens,pos,rule)
if pos > numel(tokens) || any(strcmp(tokens{pos},{')','and','or'}))
    error('Cannot parse the gene rule "%s"',rule)
elseif strcmp(tokens{pos},'(')
    [dnf,pos] = parseOr(tokens,pos+1,rule);
    if pos > numel(tokens) || ~strcmp(tokens{pos},')')
        error('Cannot parse the gene rule "%s"',rule)
    end
    pos = pos + 1;
else
    dnf = {tokens(pos)};
    pos = pos + 1;
end
end
