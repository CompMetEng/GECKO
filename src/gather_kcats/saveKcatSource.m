function filename = saveKcatSource(model, kcatList, name, varargin)
% saveKcatSource  Write a kcatList to a kcat source file of the project.
%
% Writes the kcat values of kcatList to data/kcats/<name>.tsv in the
% project folder, the file that loadKcatSource reads back. Rows are keyed
% by their conventional reaction and enzyme set (see getEcRxnKeys), not
% by model.ec.rxns, so the file stays valid when the ecModel is rebuilt.
% kcatsFromBrenda, kcatsFromDLKcat and kcatsFromOKP write these files for
% their sources; use this function for a kcatList made in another way.
%
% The file is UTF-8 text. It starts with '#' header lines (source,
% generator, parameters, data, inputs, kind, created), then a tab-separated table
% with the columns rxn, enzymes, substrate, kcat, log10_sd, source,
% detail, ec_code and note, sorted by all columns from rxn onwards.
% Left out are:
% - rows whose kcat is not a positive finite number (0 means no value
%   was found);
% - rows of model.ec reactions without enzymes, which have no enzyme
%   constraint and could not be told apart from their isozymes.
%
% Parameters
% ----------
% model : struct
%     the ecModel the kcatList refers to.
% kcatList : struct
%     kcat values as returned by kcatsFromBrenda, fuzzyKcatMatching,
%     kcatsFromDLKcat, kcatsFromOKP or mergeKcats:
%     fields rxns and kcats, optionally source, substrates, eccodes,
%     wildcardLvl, origin, kcatSource, log10sd and detail (further
%     key=value pairs for the detail column).
% name : char
%     name of the source; the file is <name>.tsv.
%
% Name-Value Arguments
% --------------------
% modelAdapter : ModelAdapter
%     a loaded model adapter (default: the current default model adapter).
% folder : char
%     folder to write to (default: data/kcats in the project folder).
% generator : char
%     what produced the values (default: 'saveKcatSource').
% parameters : struct
%     settings used to produce the values, written as compact JSON with
%     sorted keys (default: none).
% data : char
%     version of the data the values come from, e.g. a BRENDA release
%     (default: empty).
% inputs : struct
%     fingerprints of the model data the values are computed from (see
%     kcatSourceInputs), written as compact JSON with sorted keys. A file
%     without them is read as before (default: none).
% kind : char
%     'gathered' (default) or 'curated'.
%
% A file whose header says 'kind: curated' or 'source: custom', or named
% custom.tsv, is never written.
%
% Returns
% -------
% filename : char
%     the file written.
%
% Examples
% --------
%     kcatList = fuzzyKcatMatching(ecModel);
%     saveKcatSource(ecModel, kcatList, 'mybrenda');
%
% See also
% --------
% kcatsFromBrenda, loadKcatSource, getEcRxnKeys

names = {'modelAdapter','folder','generator','parameters','data','inputs','kind'};
checkOptions(varargin, names, 'saveKcatSource');
p = parseRAVENargs(varargin, { ...
    'modelAdapter', []; ...
    'folder',       []; ...
    'generator',    'saveKcatSource'; ...
    'parameters',   struct(); ...
    'data',         ''; ...
    'inputs',       struct(); ...
    'kind',         'gathered'});
kind = validatestring(p.kind, {'gathered','curated'});
name = char(name);
filename = kcatSourceFile(name, p.folder, p.modelAdapter);

[baseRxns, enzymeSets] = getEcRxnKeys(model);
[found, idx] = ismember(kcatList.rxns(:), model.ec.rxns);
if ~all(found)
    error('saveKcatSource:unknownRxns', '%s', ravenList( ...
        'These kcatList reactions are not in model.ec.rxns:', kcatList.rxns(~found), false));
end

n = numel(kcatList.rxns);
kcats = double(kcatList.kcats(:));
if numel(kcats) ~= n
    error('saveKcatSource:fields', 'kcatList.kcats and kcatList.rxns differ in length.')
end
substrate = textColumn(kcatList, 'substrates', n);
ecCode    = textColumn(kcatList, 'eccodes', n);
extra     = textColumn(kcatList, 'detail', n);
if isfield(kcatList, 'kcatSource')
    source = textColumn(kcatList, 'kcatSource', n);
elseif isfield(kcatList, 'source')
    source = repmat({char(kcatList.source)}, n, 1);
else
    source = repmat({name}, n, 1);
end
wc     = numColumn(kcatList, 'wildcardLvl', n);
origin = numColumn(kcatList, 'origin', n);
sd     = numColumn(kcatList, 'log10sd', n);

keep = kcats > 0 & isfinite(kcats);
noEnzymes = keep & cellfun(@isempty, enzymeSets(idx));
if any(noEnzymes)
    fprintf('%d kcats of reactions without enzymes are not written to %s.\n', sum(noEnzymes), filename);
end
keep = find(keep & ~noEnzymes);

clean = @(c) regexprep(string(c(:)), '[\t\r\n]', ' ');
rows = strings(numel(keep), 9);
if ~isempty(keep)
    wcText = strings(numel(keep), 1);
    hasWc = ~isnan(wc(keep));
    wcText(hasWc) = "wc=" + string(fix(wc(keep(hasWc))));
    originText = strings(numel(keep), 1);
    hasOrigin = ~isnan(origin(keep));
    originText(hasOrigin) = "origin=" + string(fix(origin(keep(hasOrigin))));
    detail = join([wcText, originText, strtrim(clean(extra(keep)))], "; ", 2);
    detail = regexprep(detail, '^(; )+|(; )+$', '');
    detail = regexprep(detail, '(; ){2,}', '; ');
    rows(:, 1) = clean(baseRxns(idx(keep)));
    rows(:, 2) = clean(enzymeSets(idx(keep)));
    rows(:, 3) = clean(substrate(keep));
    rows(:, 4) = formatNumbers(kcats(keep));
    rows(:, 5) = formatNumbers(sd(keep));
    rows(:, 6) = clean(source(keep));
    rows(:, 7) = detail;
    rows(:, 8) = clean(ecCode(keep));
    % Sorted by the columns in this order, as geckopy sorts tuples: one key
    % per row, the fields joined by a character below any in the text.
    [~, order] = sort(join(rows(:, [1 2 3 6 4 5 7 8 9]), char(1), 2));
    rows = rows(order, :);
end

folder = fileparts(filename);
if ~isfolder(folder)
    mkdir(folder);
end
fid = fopen(filename, 'w', 'n', 'UTF-8');
if fid < 0
    error('saveKcatSource:write', 'Cannot write %s', filename)
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '# source: %s\n', name);
fprintf(fid, '# generator: %s (GECKO %s)\n', cleanText(p.generator), geckoVersion());
fprintf(fid, '# parameters: %s\n', kcatSourceJson(p.parameters));
fprintf(fid, '# data: %s\n', cleanText(p.data));
if ~isempty(fieldnames(p.inputs))
    fprintf(fid, '# inputs: %s\n', kcatSourceJson(p.inputs));
end
fprintf(fid, '# kind: %s\n', kind);
fprintf(fid, '# created: %s\n', char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')));
fprintf(fid, 'rxn\tenzymes\tsubstrate\tkcat\tlog10_sd\tsource\tdetail\tec_code\tnote\n');
if ~isempty(rows)
    fprintf(fid, '%s\n', join(rows, sprintf('\t'), 2));
end
end

function col = textColumn(s, field, n)
% A kcatList field as an n x 1 cell of char; a cell of several entries
% (e.g. all substrates of a reaction) is joined by '; '.
col = repmat({''}, n, 1);
if ~isfield(s, field) || isempty(s.(field))
    return
end
v = s.(field);
if ischar(v) || isstring(v)
    v = cellstr(v);
end
if numel(v) ~= n
    error('saveKcatSource:fields', 'kcatList.%s and kcatList.rxns differ in length.', field)
end
for i = 1:n
    e = v{i};
    if iscell(e)
        e = strjoin(cellfun(@char, e(:)', 'UniformOutput', false), '; ');
    elseif isstring(e)
        e = char(e);
    elseif ~ischar(e)
        e = '';
    end
    col{i} = e;
end
end

function col = numColumn(s, field, n)
col = nan(n, 1);
if isfield(s, field) && ~isempty(s.(field))
    if numel(s.(field)) ~= n
        error('saveKcatSource:fields', 'kcatList.%s and kcatList.rxns differ in length.', field)
    end
    col = double(s.(field)(:));
end
end

function t = formatNumbers(x)
% formatKcatNumber for a vector, in a few vectorized passes.
x = x(:);
t = strings(numel(x), 1);
whole = isfinite(x) & x == round(x) & abs(x) < 1e15;
t(whole) = compose('%d', x(whole));
t(isinf(x) & x > 0) = "Inf";
t(isinf(x) & x < 0) = "-Inf";
open = find(isfinite(x) & ~whole);
for digits = 1:17
    if isempty(open)
        break
    end
    candidate = compose(sprintf('%%.%dg', digits), x(open));
    hit = str2double(candidate) == x(open);
    t(open(hit)) = candidate(hit);
    open = open(~hit);
end
end

function t = cleanText(t)
t = regexprep(char(t), '[\t\r\n]', ' ');
end

function v = geckoVersion()
v = '';
file = fullfile(findGECKOroot, 'version.txt');
if isfile(file)
    v = strtrim(fileread(file));
end
end

function filename = kcatSourceFile(name, folder, modelAdapter)
name = char(name);
if isempty(regexp(name, '^[A-Za-z0-9_.-]+$', 'once'))
    error('saveKcatSource:invalidName', ...
        'The source name "%s" may only contain letters, digits, ''_'', ''-'' and ''.''.', name)
end
if isempty(folder)
    if isempty(modelAdapter)
        modelAdapter = ModelAdapterManager.getDefault();
        if isempty(modelAdapter)
            error('Either send in a modelAdapter or set the default model adapter in the ModelAdapterManager.')
        end
    end
    folder = fullfile(modelAdapter.params.path, 'data', 'kcats');
end
filename = fullfile(char(folder), [name '.tsv']);
if strcmpi(name, 'custom')
    error('saveKcatSource:curated', ['custom.tsv holds curated kcats and is not ' ...
        'written by GECKO; edit it by hand.'])
end
if isfile(filename)
    meta = readHeaderLines(filename);
    if (isfield(meta, 'kind') && strcmpi(meta.kind, 'curated')) || ...
            (isfield(meta, 'source') && strcmpi(meta.source, 'custom'))
        error('saveKcatSource:curated', '%s is curated by hand and is not overwritten.', filename)
    end
end
end

function meta = readHeaderLines(filename)
% Only the header lines at the top, so that a damaged table does not stop
% a gathered file from being written again.
meta = struct();
fid = fopen(filename, 'r', 'n', 'UTF-8');
if fid < 0
    return
end
cleanup = onCleanup(@() fclose(fid));
line = fgetl(fid);
if ischar(line)
    line = regexprep(line, ['^' char(65279)], '');
end
while ischar(line) && (isempty(strtrim(line)) || startsWith(unquoteField(line), '#'))
    [key, value] = parseHeaderLine(line);
    if ~isempty(key)
        meta.(key) = value;
    end
    line = fgetl(fid);
end
end

function j = kcatSourceJson(v)
if isstruct(v) && isscalar(v)
    f = sort(fieldnames(v));
    parts = cell(1, numel(f));
    for k = 1:numel(f)
        parts{k} = [jsonString(f{k}) ':' kcatSourceJson(v.(f{k}))];
    end
    j = ['{' strjoin(parts, ',') '}'];
elseif ischar(v) || (isstring(v) && isscalar(v))
    j = jsonString(char(v));
elseif iscell(v)
    j = ['[' strjoin(cellfun(@kcatSourceJson, v(:)', 'UniformOutput', false), ',') ']'];
elseif (isnumeric(v) || islogical(v)) && numel(v) ~= 1
    j = ['[' strjoin(arrayfun(@kcatSourceJson, v(:)', 'UniformOutput', false), ',') ']'];
elseif islogical(v)
    j = 'false';
    if v
        j = 'true';
    end
elseif isnumeric(v)
    if ~isfinite(v)
        j = 'null';
    else
        j = formatKcatNumber(double(v));
    end
elseif isempty(v)
    j = 'null';
else
    error('kcatSourceJson:type', 'Parameters of class %s cannot be written.', class(v))
end
end

function s = jsonString(s)
% JSON escapes, as Python's json.dumps(ensure_ascii=False).
out = '';
for c = s
    switch c
        case '"', out = [out '\"']; %#ok<AGROW>
        case '\', out = [out '\\']; %#ok<AGROW>
        case char(8), out = [out '\b']; %#ok<AGROW>
        case char(9), out = [out '\t']; %#ok<AGROW>
        case char(10), out = [out '\n']; %#ok<AGROW>
        case char(12), out = [out '\f']; %#ok<AGROW>
        case char(13), out = [out '\r']; %#ok<AGROW>
        otherwise
            if double(c) < 32
                out = [out sprintf('\\u%04x', double(c))]; %#ok<AGROW>
            else
                out = [out c]; %#ok<AGROW>
            end
    end
end
s = ['"' out '"'];
end

function t = formatKcatNumber(x)
if isnan(x)
    t = '';
elseif isinf(x)
    t = 'Inf';
    if x < 0
        t = '-Inf';
    end
elseif x == round(x) && abs(x) < 1e15
    t = sprintf('%d', x);
else
    for digits = 1:17
        t = sprintf('%.*g', digits, x);
        if str2double(t) == x
            break
        end
    end
end
end

function [key, value] = parseHeaderLine(line)
key = ''; value = '';
tok = regexp(unquoteField(line), '^\s*#\s*([A-Za-z][A-Za-z0-9_]{0,62})\s*:\s?(.*)$', 'tokens', 'once');
if ~isempty(tok)
    key = lower(tok{1});
    value = strtrim(tok{2});
end
end

function t = unquoteField(t)
t = strtrim(t);
if numel(t) >= 2 && t(1) == '"' && t(end) == '"'
    t = strtrim(strrep(t(2:end-1), '""', '"'));
end
end

function checkOptions(args, names, functionName)
% Options are name-value pairs with known names, so a misspelled option is
% an error instead of being taken as a positional argument.
id = [functionName ':arguments'];
given = args(1:2:end);
if mod(numel(args), 2) ~= 0 || ~all(cellfun(@(x) ischar(x) || (isstring(x) && isscalar(x)), given))
    error(id, 'Options of %s are name-value pairs. Options: %s.', functionName, strjoin(names, ', '))
end
unknown = setdiff(cellfun(@char, given, 'UniformOutput', false), names);
if ~isempty(unknown)
    error(id, 'Unknown option of %s: %s. Options: %s.', functionName, strjoin(unknown, ', '), ...
        strjoin(names, ', '))
end
end
