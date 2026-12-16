%% GCP GED group figures
%
% Contrast slope, frequency shift, and combined component overviews.
% Reads the feature file written by 2_feature_extraction/GCP_eeg_fex_GED.m.
% Figure GCP_eeg_GED_components_allsubjects.png is consumed by
% GCP_assemble_manuscript_figures.m (Supplementary Figure S1).

%% Setup
startup
[~, paths, colors, headmodel] = setup('GCP');
ged_path = fullfile(paths.features, 'GCP_eeg_GED.mat');
ged = load(ged_path, ...
    'all_condition_peak_freq', 'all_condition_peak_power', ...
    'all_topos', 'all_topo_labels', 'all_combined_spectrum', 'all_combined_eigenvalue', ...
    'scan_freqs', 'subjects', 'condLabels');

subjects = ged.subjects;
condLabels = ged.condLabels;
scan_freqs = ged.scan_freqs;
nSubj = numel(subjects);
analysis_freq_range = [scan_freqs(1), scan_freqs(end)];
all_condition_peak_freq = ged.all_condition_peak_freq;
all_condition_peak_power = ged.all_condition_peak_power;

fig_save_dir_ged = fullfile(paths.figures, 'eeg', 'ged');
fig_save_dir_component_selection = fullfile(fig_save_dir_ged, 'component_selection');
if ~exist(fig_save_dir_ged, 'dir'), mkdir(fig_save_dir_ged); end
if ~exist(fig_save_dir_component_selection, 'dir'), mkdir(fig_save_dir_component_selection); end

%% Contrast slope and 100% minus 25% frequency shift
close all
fig_cond_slope = figure('Position', [0 0 1512 982], 'Color', 'w');

slope_post = compute_condition_separation_from_matrix(all_condition_peak_freq);
delta_post = all_condition_peak_freq(4, :) - all_condition_peak_freq(1, :);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile; hold on;
valid_slope = isfinite(slope_post);
slope_vals = slope_post(valid_slope);
if ~isempty(slope_vals)
    boxplot(slope_vals(:), ones(numel(slope_vals), 1), 'Colors', 'k', ...
        'Symbol', '', 'Widths', 0.2);
    xj = 1 + (rand(numel(slope_vals), 1) - 0.5) * 0.10;
    scatter(xj, slope_vals(:), 250, [0.35 0.35 0.35], 'filled', ...
        'MarkerFaceAlpha', 0.75, 'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
yline(0, 'k--', 'LineWidth', 1.0);
xlim([0.45 1.45]);
ylim(compute_symmetric_ylim(slope_vals, 0.15, 0.4));
set(gca, 'XTick', 1, 'XTickLabel', {'Combined GED'}, ...
    'FontSize', 16, 'LineWidth', 1.2, 'TickDir', 'out', 'Box', 'off');
ylabel('Slope across contrast conditions [Hz/condition]', 'FontSize', 18, 'FontWeight', 'bold');
title('Contrast Condition Slope', 'FontSize', 20, 'FontWeight', 'bold');

nexttile; hold on;
valid_delta = isfinite(delta_post);
delta_vals = delta_post(valid_delta);
if ~isempty(delta_vals)
    boxplot(delta_vals(:), ones(numel(delta_vals), 1), 'Colors', 'k', ...
        'Symbol', '', 'Widths', 0.2);
    xj = 1 + (rand(numel(delta_vals), 1) - 0.5) * 0.10;
    scatter(xj, delta_vals(:), 250, [0.35 0.35 0.35], 'filled', ...
        'MarkerFaceAlpha', 0.75, 'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
yline(0, 'k--', 'LineWidth', 1.0);
xlim([0.45 1.45]);
ylim(compute_symmetric_ylim(delta_vals, 0.15, 1));
set(gca, 'XTick', 1, 'XTickLabel', {'Combined GED'}, ...
    'FontSize', 16, 'LineWidth', 1.2, 'TickDir', 'out', 'Box', 'off');
ylabel('\Delta median (100% - 25%) [Hz]', 'FontSize', 18, 'FontWeight', 'bold');
title('Median Frequency Shift (100% - 25%)', 'FontSize', 20, 'FontWeight', 'bold');

save_figure_png(fig_cond_slope, fullfile(fig_save_dir_ged, 'GCP_eeg_GED_condition_slope.png'));

%% Subject bars: gamma frequency shift
close all
fig_cond_shift_bar_freq = figure('Position', [0 0 1512 982], 'Color', 'w');
valid_delta = isfinite(delta_post);
subj_idx = find(valid_delta);
delta_vals = delta_post(valid_delta);
bar(subj_idx, delta_vals, 0.75, 'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'k');
hold on;
yline(0, 'k--', 'LineWidth', 1.2);
xlim([0.5 max(subj_idx) + 0.5]);
ylim(compute_symmetric_ylim(delta_vals, 0.15, 1));
xticks(subj_idx);
if exist('subjects', 'var') == 1 && numel(subjects) >= max(subj_idx) && numel(subj_idx) <= 35
    xticklabels(subjects(subj_idx));
end
xlabel('Subject', 'FontSize', 18, 'FontWeight', 'bold');
ylabel('\Delta Frequency Shift (100% - 25%) [Hz]', 'FontSize', 18, 'FontWeight', 'bold');
title('Gamma Frequency Shift', 'FontSize', 20, 'FontWeight', 'bold');
set(gca, 'FontSize', 14, 'LineWidth', 1.2, 'TickDir', 'out', 'Box', 'off');
save_figure_png(fig_cond_shift_bar_freq, fullfile(fig_save_dir_ged, 'GCP_eeg_GED_bar_GammaFreq.png'));

%% Frequency trajectories anchored at 25% contrast
fig_condition_shift_freq = figure('Position', [0 0 1512 982], 'Color', 'w');
hold on;

dat_freq = all_condition_peak_freq;
dat_freq_shift = dat_freq - dat_freq(1, :);

for s = 1:nSubj
    y_subj = dat_freq_shift(:, s);
    valid_subj = isfinite(y_subj);
    if sum(valid_subj) >= 2
        plot(find(valid_subj), y_subj(valid_subj), '-o', ...
            'Color', [0.75 0.75 0.75], 'LineWidth', 1.2, ...
            'MarkerFaceColor', [0.75 0.75 0.75], 'MarkerSize', 6);
    end
end

med_freq_shift = nanmedian(dat_freq_shift, 2);
mad_freq_shift = nan(4, 1);
for c = 1:4
    mad_freq_shift(c) = robust_mad(dat_freq_shift(c, :));
end
errorbar(1:4, med_freq_shift, mad_freq_shift, '-o', ...
    'Color', colors(4, :), 'LineWidth', 3, 'CapSize', 10, ...
    'MarkerFaceColor', colors(4, :), 'MarkerSize', 8);

yline(0, 'k--', 'LineWidth', 1.5);
set(gca, 'XTick', 1:4, 'XTickLabel', strcat(condLabels, ' Contrast'), ...
    'FontSize', 18, 'Box', 'off');
xlim([0.5 4.5]);
ylim(compute_symmetric_ylim(dat_freq_shift(:), 0.15, 1));
xlabel('Contrast condition');
ylabel('\Delta Gamma Frequency [Hz]');
title('Gamma Peak Frequency Shift', ...
    'FontSize', 24, 'FontWeight', 'bold');
save_figure_png(fig_condition_shift_freq, fullfile(fig_save_dir_ged, 'GCP_eeg_GED_condition_shift_frequency.png'));

%% Peak power trajectories anchored at 25% contrast
fig_condition_shift_power = figure('Position', [0 0 1512 982], 'Color', 'w');
hold on;

dat_power = all_condition_peak_power;
dat_power_shift = dat_power - dat_power(1, :);

for s = 1:nSubj
    y_subj = dat_power_shift(:, s);
    valid_subj = isfinite(y_subj);
    if sum(valid_subj) >= 2
        plot(find(valid_subj), y_subj(valid_subj), '-o', ...
            'Color', [0.75 0.75 0.75], 'LineWidth', 1.2, ...
            'MarkerFaceColor', [0.75 0.75 0.75], 'MarkerSize', 6);
    end
end

med_power_shift = nanmedian(dat_power_shift, 2);
mad_power_shift = nan(4, 1);
for c = 1:4
    mad_power_shift(c) = robust_mad(dat_power_shift(c, :));
end
errorbar(1:4, med_power_shift, mad_power_shift, '-o', ...
    'Color', colors(4, :), 'LineWidth', 3, 'CapSize', 10, ...
    'MarkerFaceColor', colors(4, :), 'MarkerSize', 8);

yline(0, 'k--', 'LineWidth', 1.5);
set(gca, 'XTick', 1:4, 'XTickLabel', strcat(condLabels, ' Contrast'), ...
    'FontSize', 18, 'Box', 'off');
xlim([0.5 4.5]);
ylim(compute_symmetric_ylim(dat_power_shift(:), 0.15, 0.2));
xlabel('Contrast condition');
ylabel('\Delta Peak Power [dB]');
title('Gamma Peak Power Shift', ...
    'FontSize', 24, 'FontWeight', 'bold');
save_figure_png(fig_condition_shift_power, fullfile(fig_save_dir_ged, 'GCP_eeg_GED_condition_shift_power.png'));

%% All-subjects combined topography and spectrum
cfg_topo_all = [];
cfg_topo_all.layout    = headmodel.layANThead;
cfg_topo_all.comment   = 'no';
cfg_topo_all.marker    = 'off';
cfg_topo_all.style     = 'straight';
cfg_topo_all.gridscale = 300;
cfg_topo_all.zlim      = 'maxabs';
cfg_topo_all.colormap  = '*RdBu';
cfg_topo_all.figure    = 'gcf';
plot_all_subjects_combined_topo_spectra( ...
    fig_save_dir_component_selection, subjects, scan_freqs, analysis_freq_range, cfg_topo_all, ...
    ged.all_topo_labels, ged.all_topos, ged.all_combined_spectrum, ged.all_combined_eigenvalue);

batch_size = 10;
for batch_start = 1:batch_size:nSubj
    batch_end = min(batch_start + batch_size - 1, nSubj);
    file_tag = sprintf('%02d-%02d', batch_start, batch_end);
    plot_subjects_combined_topo_spectra_grid( ...
        fig_save_dir_component_selection, subjects, batch_start:batch_end, scan_freqs, analysis_freq_range, cfg_topo_all, ...
        ged.all_topo_labels, ged.all_topos, ged.all_combined_spectrum, file_tag);
end

fprintf('[GED VIZ] Group figures saved under %s\n', fig_save_dir_ged);

%% Local functions

function [slope_vec, delta_vec] = compute_condition_separation_from_matrix(dat)
% Per-subject contrast slope and high-minus-low delta from a 4 x nSubj matrix.
nSubj_local = size(dat, 2);
slope_vec = nan(1, nSubj_local);
delta_vec = nan(1, nSubj_local);
for s = 1:nSubj_local
    y = dat(:, s);
    valid_y = isfinite(y);
    if sum(valid_y) >= 2
        p = polyfit(find(valid_y), y(valid_y)', 1);
        slope_vec(s) = p(1);
    end
    if isfinite(y(1)) && isfinite(y(4))
        delta_vec(s) = y(4) - y(1);
    end
end
end

function ylims = compute_symmetric_ylim(vals, pad_frac, min_half_range)
% Symmetric y-limits around zero from data range and padding.
if ~isfinite(pad_frac) || pad_frac < 0
    pad_frac = 0.15;
end
if ~isfinite(min_half_range) || min_half_range <= 0
    min_half_range = 1;
end
vals = vals(:);
vals = vals(isfinite(vals));
if isempty(vals)
    half_range = min_half_range;
else
    max_abs = max(abs(vals));
    if ~isfinite(max_abs)
        max_abs = min_half_range;
    end
    half_range = max(max_abs * (1 + pad_frac), min_half_range);
end
ylims = [-half_range, half_range];
end

function m = robust_mad(x)
% Median absolute deviation (normalized) of finite samples.
x = x(:);
x = x(isfinite(x));
if isempty(x)
    m = 0;
    return;
end
m = mad(x, 1);
if ~isfinite(m) || m <= eps
    m = std(x);
end
if ~isfinite(m) || m <= eps
    m = 0;
end
end

function save_figure_png(fig_handle, out_path)
% Save a figure as PNG at 300 dpi.
if isempty(fig_handle) || ~ishandle(fig_handle)
    return;
end
if isempty(out_path)
    return;
end
out_dir = fileparts(out_path);
if ~isempty(out_dir) && ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
drawnow;
pause(0.05);
set(fig_handle, 'PaperPositionMode', 'auto');
print(fig_handle, out_path, '-dpng', '-r300');
end

function format_power_change_db_axis(axh)
% Format y-tick labels on a power-change (dB) axis.
if isempty(axh) || ~isgraphics(axh, 'axes')
    axh = gca;
end
yt = get(axh, 'YTick');
if isempty(yt)
    return;
end
yt_lbl = arrayfun(@(v) sprintf('%g', v), yt, 'UniformOutput', false);
set(axh, 'YTickLabel', yt_lbl);
end

function plot_all_subjects_combined_topo_spectra( ...
    save_dir, subjects, scan_freqs, analysis_freq_range, cfg_topo, ...
    all_topo_labels, all_topos, all_combined_spectrum, all_combined_eigenvalue)
% Group overview of combined GED topographies and spectra.
% Electrodes used in further analyses (occipital region) are marked on the topoplots.
% all_combined_eigenvalue is accepted for call-site compatibility and unused here.
if nargin >= 9 && ~isempty(all_combined_eigenvalue)
    % Kept so existing call signatures remain valid.
end
nSubj = numel(subjects);
n_rows = 2;
n_cols = 5;
n_slots = n_rows * n_cols;
if nSubj > n_slots
    warning('GED:AllSubjectsOverview', ...
        'More than %d subjects; only the first %d are shown in the overview figure.', ...
        n_slots, n_slots);
end
n_plot = min(nSubj, n_slots);

fig = figure('Position', [0 0 1512 982], 'Color', 'w');
left_m = 0.04;
right_m = 0.99;
bottom_m = 0.05;
top_m = 0.97;
gap_x = 0.025;
gap_y = 0.06;
inner_gap = 0.02;
topo_frac = 0.55;
cell_w = (right_m - left_m - (n_cols - 1) * gap_x) / n_cols;
cell_h = (top_m - bottom_m - (n_rows - 1) * gap_y) / n_rows;

for subj = 1:n_plot
    row = ceil(subj / n_cols);
    col = mod(subj - 1, n_cols) + 1;
    x0 = left_m + (col - 1) * (cell_w + gap_x);
    y0 = bottom_m + (n_rows - row) * (cell_h + gap_y);
    h_spec = cell_h * (1 - topo_frac) - inner_gap / 2;
    h_topo = cell_h * topo_frac - inner_gap / 2;
    has_component = ~(isempty(all_topos{subj}) || isempty(all_topo_labels{subj}) || ...
        all(~isfinite(all_topos{subj}(:))) || isempty(all_combined_spectrum{subj}) || ...
        all(~isfinite(all_combined_spectrum{subj}(:))));
    subj_title = sprintf('Participant %s', subjects{subj});

    axes('Position', [x0, y0 + h_spec + inner_gap, cell_w, h_topo]);
    if ~has_component
        axis off;
        text(0.5, 0.5, 'NO ELIGIBLE GED COMPONENT', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 11, 'FontWeight', 'bold', 'Color', [0.7 0.1 0.1], 'Interpreter', 'none');
    else
        topo_vec = all_topos{subj};
        topo_labels = all_topo_labels{subj};
        topo_data = [];
        topo_data.label = topo_labels;
        topo_data.avg = topo_vec(:);
        topo_data.dimord = 'chan';
        topo_vals = topo_vec(isfinite(topo_vec));
        topo_clim = max(abs(topo_vals));
        if ~isfinite(topo_clim) || topo_clim <= 0
            topo_clim = 1;
        end
        cfg_ci = cfg_topo;
        cfg_ci.zlim = [-topo_clim topo_clim];

        try
            ft_topoplotER(cfg_ci, topo_data);
        catch
            imagesc(topo_vec(:)); axis tight;
            caxis([-topo_clim topo_clim]);
        end
    end
    set(gca, 'FontSize', 8);
    title(subj_title, 'FontSize', 15, 'FontWeight', 'bold', 'Interpreter', 'none');

    axes('Position', [x0, y0, cell_w, h_spec]);
    hold on;
    if ~has_component
        axis off;
    else
        spec_vec = all_combined_spectrum{subj};
        plot(scan_freqs, spec_vec, '-', 'Color', [0 0 0], 'LineWidth', 1.5);
        xlim([analysis_freq_range(1) analysis_freq_range(2)]);
        spec_finite = spec_vec(isfinite(spec_vec));
        if ~isempty(spec_finite)
            sp_min = min(spec_finite);
            sp_max = max(spec_finite);
            if isfinite(sp_min) && isfinite(sp_max) && sp_min < sp_max
                sp_range = sp_max - sp_min;
                ylim([sp_min - 0.12 * sp_range, sp_max + 0.20 * sp_range]);
            end
        end
        format_power_change_db_axis(gca);
        if col == 1
            ylabel('Power [dB]', 'FontSize', 8);
        end
        if row == n_rows
            xlabel('Frequency [Hz]', 'FontSize', 8);
        end
        box on;
        set(gca, 'FontSize', 8);
    end
end

save_figure_png(fig, fullfile(save_dir, 'GCP_eeg_GED_components_allsubjects.png'));
close(fig);
end

function plot_subjects_combined_topo_spectra_grid( ...
    save_dir, subjects, subject_idx, scan_freqs, analysis_freq_range, cfg_topo, ...
    all_topo_labels, all_topos, all_combined_spectrum, file_tag)
% Grid overview of combined GED topographies and spectra.
% Same layout as the all-subjects overview: topography above spectrum, 2 x 5.
% subject_idx selects which subjects fill the grid (at most 10).
if nargin < 10 || isempty(file_tag)
    file_tag = 'batch';
end

n_rows = 2;
n_cols = 5;
n_slots = n_rows * n_cols;
subject_idx = subject_idx(:)';
subject_idx = subject_idx(subject_idx >= 1 & subject_idx <= numel(subjects));
if numel(subject_idx) > n_slots
    warning('GED:SubjectGridOverview', ...
        'More than %d subjects in one grid; only the first %d are shown.', ...
        n_slots, n_slots);
end
n_plot = min(numel(subject_idx), n_slots);
if n_plot < 1
    return;
end

fig = figure('Position', [0 0 1512 982], 'Color', 'w');
left_m = 0.04;
right_m = 0.99;
bottom_m = 0.05;
top_m = 0.97;
gap_x = 0.025;
gap_y = 0.06;
inner_gap = 0.02;
topo_frac = 0.55;
cell_w = (right_m - left_m - (n_cols - 1) * gap_x) / n_cols;
cell_h = (top_m - bottom_m - (n_rows - 1) * gap_y) / n_rows;

for slot = 1:n_plot
    subj = subject_idx(slot);
    row = ceil(slot / n_cols);
    col = mod(slot - 1, n_cols) + 1;
    x0 = left_m + (col - 1) * (cell_w + gap_x);
    y0 = bottom_m + (n_rows - row) * (cell_h + gap_y);
    h_spec = cell_h * (1 - topo_frac) - inner_gap / 2;
    h_topo = cell_h * topo_frac - inner_gap / 2;

    topo_labels = {};
    topo_vec = [];
    spec_vec = [];
    if numel(all_topo_labels) >= subj
        topo_labels = all_topo_labels{subj};
    end
    if numel(all_topos) >= subj
        topo_vec = all_topos{subj};
    end
    if numel(all_combined_spectrum) >= subj
        spec_vec = all_combined_spectrum{subj};
    end
    has_component = ~(isempty(topo_vec) || isempty(topo_labels) || ...
        all(~isfinite(topo_vec(:))) || isempty(spec_vec) || ...
        all(~isfinite(spec_vec(:))));
    subj_title = sprintf('Participant %s', subjects{subj});

    axes('Position', [x0, y0 + h_spec + inner_gap, cell_w, h_topo]);
    if ~has_component
        axis off;
        text(0.5, 0.5, 'NO ELIGIBLE GED COMPONENT', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', 11, 'FontWeight', 'bold', 'Color', [0.7 0.1 0.1], 'Interpreter', 'none');
    else
        topo_data = [];
        topo_data.label = topo_labels;
        topo_data.avg = topo_vec(:);
        topo_data.dimord = 'chan';
        topo_vals = topo_vec(isfinite(topo_vec));
        topo_clim = max(abs(topo_vals));
        if ~isfinite(topo_clim) || topo_clim <= 0
            topo_clim = 1;
        end
        cfg_ci = cfg_topo;
        cfg_ci.zlim = [-topo_clim topo_clim];

        try
            ft_topoplotER(cfg_ci, topo_data);
        catch
            imagesc(topo_vec(:)); axis tight;
            caxis([-topo_clim topo_clim]);
        end
    end
    set(gca, 'FontSize', 8);
    title(subj_title, 'FontSize', 15, 'FontWeight', 'bold', 'Interpreter', 'none');

    axes('Position', [x0, y0, cell_w, h_spec]);
    hold on;
    if ~has_component
        axis off;
    else
        plot(scan_freqs, spec_vec, '-', 'Color', [0 0 0], 'LineWidth', 1.5);
        xlim([analysis_freq_range(1) analysis_freq_range(2)]);
        spec_finite = spec_vec(isfinite(spec_vec));
        if ~isempty(spec_finite)
            sp_min = min(spec_finite);
            sp_max = max(spec_finite);
            if isfinite(sp_min) && isfinite(sp_max) && sp_min < sp_max
                sp_range = sp_max - sp_min;
                ylim([sp_min - 0.12 * sp_range, sp_max + 0.20 * sp_range]);
            end
        end
        format_power_change_db_axis(gca);
        if col == 1
            ylabel('Power [dB]', 'FontSize', 8);
        end
        if row == n_rows
            xlabel('Frequency [Hz]', 'FontSize', 8);
        end
        box on;
        set(gca, 'FontSize', 8);
    end
end

outName = sprintf('GCP_eeg_GED_components_subjects_%s.png', file_tag);
save_figure_png(fig, fullfile(save_dir, outName));
close(fig);
end
