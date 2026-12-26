function inputs = kcatSourceInputs(model, keys)
% kcatSourceInputs  Fingerprints of what a kcat source is computed from.
%
% Gives one SHA-256 fingerprint (hexadecimal) per kind of model data, so that
% a kcat source file can record the data it was computed from and
% updateKcatSources can tell whether the model has changed since. The
% fingerprint of a kind is made from lines of text, sorted, joined by a
% line feed and encoded as UTF-8; geckopy makes the same fingerprints
% (kcat_source_inputs).
%
% - ec: the conventional reaction and the EC numbers of each model.ec
%   reaction (tab separated);
% - enzymes: the conventional reaction and the enzymes of each model.ec
%   reaction (see getEcRxnKeys);
% - sequences: each enzyme and its protein sequence;
% - smiles: the name and SMILES of each metabolite with a SMILES.
%
% The standard enzyme and its reactions (see getStandardKcat) are left out:
% no source is computed from them.
%
% Parameters
% ----------
% model : struct
%     an ecModel (with ecModel.ec structure).
% keys : cell
%     the kinds to fingerprint: ec, enzymes, sequences and smiles.
%
% Returns
% -------
% inputs : struct
%     one field per kind, the fingerprint as char.
%
% Examples
% --------
%     inputs = kcatSourceInputs(ecModel, {'ec', 'smiles'});
%
% See also
% --------
% saveKcatSource, updateKcatSources, getEcRxnKeys

[baseRxns, enzymeSets] = getEcRxnKeys(model);
keepRow = ~strcmp(enzymeSets(:), 'standard');
baseRxns = baseRxns(keepRow);
enzymeSets = enzymeSets(keepRow);
inputs = struct();
keys = cellstr(keys);
for k = keys(:)'
    switch k{1}
        case 'ec'
            eccodes = repmat({''}, numel(baseRxns), 1);
            if isfield(model.ec, 'eccodes')
                eccodes = model.ec.eccodes(keepRow);
                eccodes = eccodes(:);
            end
            lines = strcat(baseRxns(:), {char(9)}, eccodes);
        case 'enzymes'
            lines = strcat(baseRxns(:), {char(9)}, enzymeSets(:));
        case 'sequences'
            lines = cell(0, 1);
            if isfield(model.ec, 'sequence') && ~isempty(model.ec.sequence)
                keepEnz = ~strcmp(model.ec.enzymes(:), 'standard');
                lines = strcat(reshape(model.ec.enzymes(keepEnz), [], 1), {char(9)}, ...
                    reshape(model.ec.sequence(keepEnz), [], 1));
            end
        case 'smiles'
            lines = cell(0, 1);
            if isfield(model, 'metSmiles')
                has = ~cellfun(@isempty, model.metSmiles);
                lines = strcat(model.metNames(has), {char(9)}, model.metSmiles(has));
            end
        otherwise
            error('kcatSourceInputs:key', 'Unknown kind of input %s. Kinds: ec, enzymes, sequences, smiles.', k{1})
    end
    inputs.(k{1}) = fingerprint(lines);
end
end

function hex = fingerprint(lines)
% SHA-256 of the sorted unique lines, joined by a line feed, as UTF-8
lines = unique(lines(:));
text = strjoin(lines', newline);
digest = java.security.MessageDigest.getInstance('SHA-256');
if ~isempty(text) % Java gets an empty array as null
    digest.update(unicode2native(text, 'UTF-8'));
end
bytes = digest.digest();
hex = lower(reshape(dec2hex(typecast(bytes, 'uint8'), 2)', 1, []));
end
