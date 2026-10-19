function fp = cache_fingerprint(setup, study)
% CACHE_FINGERPRINT What a cached raw result depends on.
%
%   fp = cache_fingerprint(setup, study) holds
%     - setup: the configuration the result was simulated with (cfg, or the
%       study's setup struct), compared field by field;
%     - the code of the study file and of every project file it reaches,
%       without comments: a project file counts as called if its name
%       appears as an identifier in the code of a file already included (a
%       static scan of this folder; it over-approximates, so it errs towards
%       invalidating a cache).
%   Comments are ignored, so editing documentation never invalidates a
%   cache, and a file named only in a comment is not a dependency. Plotting
%   and paper-formatting files (NOT_NUMERICAL) are never followed; any edit
%   to the code of a simulation file invalidates.
%
%   The long studies (sar_study, search_mission, strip_mission, rubble_study)
%   save fp as cache_fp in every raw file under tempdir and reuse a file only
%   if cache_matches finds the same fingerprint: a stale slice is simulated
%   again, and the analysis refuses raw files from another configuration or
%   code version instead of mixing them.

    NOT_NUMERICAL = {'plot_studies', 'plot_saved_results', 'dashboard_visualizer', 'export_figures', ...
        'paper_figures', 'paper_tables', 'paper_metrics'};
    root = fileparts(mfilename('fullpath'));
    d = dir(fullfile(root, '*.m'));
    project = erase({d.name}, '.m');
    texts = containers.Map();
    todo = {study};
    while ~isempty(todo)
        name = todo{1};
        todo(1) = [];
        if isKey(texts, name)
            continue;
        end
        txt = code_only(fileread(fullfile(root, [name, '.m'])));
        texts(name) = txt;
        ids = unique(regexp(txt, '[A-Za-z]\w*', 'match'));
        todo = [todo, setdiff(intersect(ids, project), [keys(texts), NOT_NUMERICAL])]; %#ok<AGROW>
    end
    fp.setup = setup;
    fp.files = keys(texts).';       % sorted
    fp.code = values(texts).';
end

function txt = code_only(txt)
% The code without comments (line comments, %{ %} blocks, text after a
% '...' continuation) and without blank lines or trailing blanks.
    lines = regexp(txt, '\r?\n', 'split');
    out = cell(size(lines)); n = 0; depth = 0;
    for i = 1:numel(lines)
        t = strtrim(lines{i});
        if strcmp(t, '%{'), depth = depth + 1; continue; end
        if depth > 0
            if strcmp(t, '%}'), depth = depth - 1; end
            continue;
        end
        L = deblank(strip_comment(lines{i}));
        if ~isempty(strtrim(L))
            n = n + 1; out{n} = L;
        end
    end
    txt = strjoin(out(1:n), newline);
end

function L = strip_comment(L)
% Cut a line at its first % (or after its ...) outside a string. A quote
% opens a char array unless it follows an identifier, a number, a closing
% bracket, a dot or another quote (then it is a transpose); a doubled quote
% inside a string is an escaped quote.
    j = 1; prev = ' ';
    while j <= numel(L)
        ch = L(j);
        if ch == '''' || ch == '"'
            if ch == '"' || ~(isstrprop(prev, 'alphanum') || any(prev == ')]}._'''))
                k = j + 1;                      % inside the string: find its end
                while k <= numel(L)
                    if L(k) == ch
                        if k < numel(L) && L(k + 1) == ch, k = k + 2; continue; end
                        break;
                    end
                    k = k + 1;
                end
                j = k + 1; prev = ch;
                continue;
            end
        elseif ch == '%'
            L = L(1:j - 1); return;
        elseif ch == '.' && j + 2 <= numel(L) && strcmp(L(j:j + 2), '...')
            L = L(1:j + 2); return;
        end
        if ~isspace(ch), prev = ch; end
        j = j + 1;
    end
end
