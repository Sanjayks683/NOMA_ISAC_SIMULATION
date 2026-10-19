function n = export_figures(out_dir)
% EXPORT_FIGURES Write every open figure to out_dir as <figure name>.png (150 dpi).
%   Returns the number of figures written.
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end
    figs = findall(0, 'Type', 'figure');
    for k = 1:numel(figs)
        exportgraphics(figs(k), fullfile(out_dir, ...
            [matlab.lang.makeValidName(get(figs(k), 'Name')), '.png']), 'Resolution', 150);
    end
    n = numel(figs);
end
