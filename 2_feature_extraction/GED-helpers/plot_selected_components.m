function plot_selected_components(save_dir, subject_id, scan_freqs, searchTopos, ...
    searchMeanPrSpectrum, eigval_vec, emg_class, ...
    eligible, ...
    post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec, ...
    cfg_topo, topo_labels, ...
    powspctrm_form_score, ...
    selected_idx)
% Selected vs rejected GED components with topography, spectrum, and gate metrics.
% When nothing is selected, the rejected components are still drawn.
nComp = numel(eigval_vec);
if nComp < 1
    return;
end
selected_mask = false(nComp, 1);
if ~isempty(selected_idx)
    selected_idx = unique(selected_idx(:));
    selected_idx = selected_idx(isfinite(selected_idx));
    selected_idx = selected_idx(selected_idx >= 1 & selected_idx <= nComp);
    selected_idx = round(selected_idx);
    selected_mask(selected_idx) = true;
end
final_eligible_mask = logical(eligible(:));
final_rejected_mask = ~final_eligible_mask;
sel_idx = find(selected_mask);
rej_idx = find(final_rejected_mask & ~selected_mask);
[~, so] = sort(eigval_vec(sel_idx), 'descend');
sel_idx = sel_idx(so);
[~, ro] = sort(eigval_vec(rej_idx), 'descend');
rej_idx = rej_idx(ro);

% Top selected/rejected components in one figure (max 5 per row):
% row 1 = selected topographies, row 2 = selected spectra,
% row 3 = rejected topographies, row 4 = rejected spectra.
% If none are selected, rejected components fill the figure (5 per row).
nCols = 5;
nShowSel = min(nCols, numel(sel_idx));
nShowRej = min(nCols, numel(rej_idx));
figSel = figure('Position', [0 0 1512 982], 'Color', 'w');
if nShowSel == 0 && nShowRej == 0
    annotation(figSel, 'textbox', [0.15 0.42 0.70 0.16], ...
        'String', 'NO ELIGIBLE COMPONENTS', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', 'FontSize', 22, 'Color', [0.85 0.05 0.05], ...
        'Interpreter', 'none');
    sgtitle(sprintf('Selected and Rejected Components: %s', subject_id), ...
        'FontSize', 14, 'FontWeight', 'bold');
    drawnow;
    pause(0.05);
    save_figure_png(figSel, fullfile(save_dir, sprintf('GCP_eeg_GED_subj%s_component_selection.png', subject_id)));
    close(figSel);
    return;
end
if nShowSel == 0
    nPlotRej = numel(rej_idx);
    nBands = ceil(nPlotRej / nCols);
    nRows = 2 * nBands;
    for band = 1:nBands
        for k = 1:nCols
            comp_slot = (band - 1) * nCols + k;
            subplot(nRows, nCols, (band - 1) * 2 * nCols + k);
            if comp_slot <= nPlotRej
                draw_component_topo(rej_idx(comp_slot), searchTopos, topo_labels, ...
                    cfg_topo, eigval_vec, powspctrm_form_score, emg_class);
            else
                axis off;
            end
            subplot(nRows, nCols, (band - 1) * 2 * nCols + nCols + k); hold on;
            if comp_slot <= nPlotRej
                draw_component_spectrum(rej_idx(comp_slot), scan_freqs, searchMeanPrSpectrum, ...
                    post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec);
            else
                axis off;
            end
        end
    end
    annotation(figSel, 'textbox', [0.010 0.12 0.040 0.76], ...
        'String', 'Rejected Components', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', 'FontSize', 14, 'Rotation', 90, 'FitBoxToText', 'off');
    sgtitle(sprintf('Rejected Components: %s (none eligible)', subject_id), ...
        'FontSize', 14, 'FontWeight', 'bold');
else
    for k = 1:nCols
        subplot(4, nCols, k);
        if k <= nShowSel
            draw_component_topo(sel_idx(k), searchTopos, topo_labels, ...
                cfg_topo, eigval_vec, powspctrm_form_score, emg_class);
        else
            axis off;
        end

        subplot(4, nCols, nCols + k); hold on;
        if k <= nShowSel
            draw_component_spectrum(sel_idx(k), scan_freqs, searchMeanPrSpectrum, ...
                post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec);
        else
            axis off;
        end

        subplot(4, nCols, 2 * nCols + k);
        if k <= nShowRej
            draw_component_topo(rej_idx(k), searchTopos, topo_labels, ...
                cfg_topo, eigval_vec, powspctrm_form_score, emg_class);
        else
            axis off;
        end

        subplot(4, nCols, 3 * nCols + k); hold on;
        if k <= nShowRej
            draw_component_spectrum(rej_idx(k), scan_freqs, searchMeanPrSpectrum, ...
                post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec);
        else
            axis off;
        end
    end
    annotation(figSel, 'textbox', [0.010 0.56 0.040 0.34], ...
        'String', 'Selected Components', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', 'FontSize', 14, 'Rotation', 90, 'FitBoxToText', 'off');
    annotation(figSel, 'textbox', [0.010 0.09 0.040 0.34], ...
        'String', 'Rejected Components', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', 'FontSize', 14, 'Rotation', 90, 'FitBoxToText', 'off');
    sgtitle(sprintf('Selected and Rejected Components: %s', subject_id), ...
        'FontSize', 14, 'FontWeight', 'bold');
end
drawnow;
pause(0.05);
save_figure_png(figSel, fullfile(save_dir, sprintf('GCP_eeg_GED_subj%s_component_selection.png', subject_id)));
close(figSel);

end

function draw_component_topo(ci, searchTopos, topo_labels, cfg_topo, eigval_vec, powspctrm_form_score, emg_class)
topo_data = [];
topo_data.label = topo_labels;
topo_data.avg = searchTopos(:, ci);
topo_data.dimord = 'chan';
cfg_ci = cfg_topo;
topo_clim_ci = scalar_abs_max(topo_data.avg, 1);
cfg_ci.zlim = [-topo_clim_ci topo_clim_ci];
try
    ft_topoplotER(cfg_ci, topo_data);
catch
    imagesc(topo_data.avg(:)); axis tight;
    caxis([-topo_clim_ci topo_clim_ci]);
end
ttl = sprintf('C%d (\\lambda=%.2f, PF=%.2f, %s)', ...
    ci, eigval_vec(ci), powspctrm_form_score(ci), emg_class{ci});
title(ttl, 'FontSize', 8, 'Interpreter', 'tex');
end

function draw_component_spectrum(ci, scan_freqs, searchMeanPrSpectrum, ...
    post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec)
spec_data = searchMeanPrSpectrum(ci, :);
plot(scan_freqs, spec_data, '-', 'Color', [0 0 0], 'LineWidth', 1.4);
yline(0, 'k--');
spec_finite = spec_data(isfinite(spec_data));
if ~isempty(spec_finite)
    spec_min = min(spec_finite);
    spec_max = max(spec_finite);
else
    spec_min = NaN;
    spec_max = NaN;
end
if isfinite(spec_min) && isfinite(spec_max) && spec_min ~= spec_max
    spec_range = spec_max - spec_min;
    ylim([spec_min - 0.10 * spec_range, spec_max + 0.10 * spec_range]);
end
[info_lines, info_viol] = build_selection_gate_info_columns( ...
    ci, post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec);
plot_rejection_info_text_columns(info_lines, info_viol);
format_power_change_db_axis(gca);
xlabel('Hz'); ylabel('Power [dB]');
box on;
end

function clim = scalar_abs_max(vals, fallback)
finite_vals = abs(vals(isfinite(vals)));
if isempty(finite_vals)
    clim = fallback;
    return;
end
clim = max(finite_vals);
if ~isscalar(clim) || ~isfinite(clim) || clim <= 0
    clim = fallback;
end
end
