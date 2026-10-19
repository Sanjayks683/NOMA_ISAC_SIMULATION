% PLOT_SAVED_RESULTS Redraw the dashboard from results/results.mat.
%
% Rebuilds all three figures from a finished main_simulation run and
% re-exports the PNGs, without re-running the Monte Carlo. Use it after
% changing only dashboard_visualizer.m.

close all;
out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
data = load(fullfile(out_dir, 'results.mat'), 'cfg', 'res', 'vis');
dashboard_visualizer(data.cfg, data.res, data.vis);
fprintf('Redrew and saved %d figures to %s\n', export_figures(out_dir), out_dir);
