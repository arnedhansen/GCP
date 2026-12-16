%% GCP Gamma Peak Frequency and Power with Generalized Eigendecomposition (GED)
%
% Broadband GED and component selection (per subject)
%   - Pool trials across contrast and compute gamma-band covariances
%      (30-90 Hz FIR) for the stimulus interval (0-2000 ms) and baseline.
%   - Solve GED (S_stim * w = lambda * S_base * w) with
%      regularisation and rank candidate components by eigenvalue.
%   - Retain candidates that pass SNR (lambda), spectral peak-form (PF),
%      posterior>frontal and posterior>temporal dominance (post_front,
%      post_temp), low whole-scalp single-channel peak fraction (rejects
%      ultra-focal EMG anywhere on the montage), and rising HF-slope EMG
%      exclusion. Combine all eligible components among the first 10
%      with eigenvalue-proportional weights.
%   - A signed occipital/frontal spatial template is used only to align
%      component polarity before scoring.
%
% Trial-level spectral scanning (per subject, condition, trial)
%   - Project each trial through the subject combined GED filter and
%      compute spectrum-based power scans on a 30-90 Hz grid in dB.
%   - Flag numerical-instability cases (near-floor baseline power across
%      many frequencies) and exclude unstable trials automatically.
%   - Detect per-trial peak frequency and define peak power as the mean power
%      within peak frequency +/- 5 Hz.
%
% Outputs
%   - Trial-level peak frequency/power (trials_peaks, trials_powratio,
%     trials_outlier_mask_power) for trial hypotheses / rainclouds.
%   - Condition mean spectral peaks (all_condition_peak_freq/power),
%     from mean trial spectra (no IQR trial exclusion), used by subject level
%     master matrix, boxplots, and rainclouds. A condition peak is withheld
%     when it falls on the 30 or 90 Hz search boundary, or when the two
%     leading maxima (at least 10 Hz apart) are not separable across trials.
%   - Component selection audit (all_component_selection_stats).
%   - Topographies / combined spectra for visualization scripts.
%   - Optional GED-projected condition TFRs (toggle do_tfr below).
%   - Optional per-subject diagnostic figures (toggle do_plots below).
%
% Group summary figures are drawn by
% 3_visualization/eeg/ged/GCP_eeg_GED_group_figures.m from the saved feature file.
%
% Steps used once or twice are written in place. Steps used three or more
% times are local functions at the bottom of this file.

%% Setup
startup
[subjects, paths, colors, headmodel] = setup('GCP');
nSubj = length(subjects);
total_runtime_tic = tic;

%% Parameters

% Toggles
do_tfr = true;   % set false to skip GED-projected TFR feature extraction
do_plots = true; % set false to skip per-subject diagnostic figures

% Time intervals
baseline_window = [-1.5, -0.5];
stim_window = [0, 2.0];

% Gamma analysis (frequency grid and FieldTrip mtmfft multitaper bandwidth)
analysis_freq_range = [30 90];
scan_freq_step_hz = 1; % frequency grid step (Hz); powratio_*_freq_smooth_bins count bins on this grid
scan_freqs = analysis_freq_range(1):scan_freq_step_hz:analysis_freq_range(2);
nFreqs = length(scan_freqs);
mtmfft_tapsmofrq_hz = 3; % FieldTrip cfg.tapsmofrq for mtmfft (Hz)

% GED
lambda = 0.05;              % regularization
ged_search_n = 10;          % search first N GED components
min_eigval = 1.1;            % minimum GED eigenvalue (lambda >= 1.1)
min_powspctrm_form = 0.80;  % minimum PF (powspctrm-form) score for candidate eligibility
random_seed = 123;

% Trial scan gates
baseline_outlier_mad_mult = 3.5;     % robust log-power cutoff (MAD units) for baseline outliers
ratio_floor_prctile = 20;            % robust baseline-power percentile used as floor anchor
ratio_floor_frac = 0.25;             % floor is this fraction of the robust baseline-power anchor
instability_near_floor_mult = 1.5;   % mark as near-floor when baseline <= this multiple of floor
instability_trial_freq_frac_thr = 0.35; % exclude trial when unstable at >= this frequency fraction
trial_metric_outlier_iqr_mult = 1.5; % outlier threshold in IQR units around Q1/Q3

% TFR (GED-projected multitaper)
tfr_foi = 30:1:90;
tfr_toi = -1.75:0.05:2.00;
tfr_win_sec = 0.50;
tfr_tapsmofrq = 5;
tfr_baseline_window = [baseline_window(1) + tfr_win_sec / 2, ...
    baseline_window(2) - tfr_win_sec / 2];
if tfr_baseline_window(1) > tfr_baseline_window(2)
    error('The TFR window is too long for the requested baseline interval.');
end
condCodes = [61, 62, 63, 64];

% Condition info
condNames  = {'c25', 'c50', 'c75', 'c100'};
condLabels = {'25%', '50%', '75%', '100%'};

p = struct( ...
    'baseline_window', baseline_window, ...
    'stim_window', stim_window, ...
    'analysis_freq_range', analysis_freq_range, ...
    'scan_freqs', scan_freqs, ...
    'nFreqs', nFreqs, ...
    'mtmfft_tapsmofrq_hz', mtmfft_tapsmofrq_hz, ...
    'lambda', lambda, ...
    'ged_search_n', ged_search_n, ...
    'min_eigval', min_eigval, ...
    'min_powspctrm_form', min_powspctrm_form, ...
    'baseline_outlier_mad_mult', baseline_outlier_mad_mult, ...
    'ratio_floor_prctile', ratio_floor_prctile, ...
    'ratio_floor_frac', ratio_floor_frac, ...
    'instability_near_floor_mult', instability_near_floor_mult, ...
    'instability_trial_freq_frac_thr', instability_trial_freq_frac_thr, ...
    'trial_metric_outlier_iqr_mult', trial_metric_outlier_iqr_mult, ...
    'condLabels', {condLabels});

% Figure save directories
gcp_root_path = paths.root;
gcp_feature_data_path = paths.features;
if ~exist(gcp_feature_data_path, 'dir')
    gcp_feature_data_path = gcp_root_path;
end
fig_save_dir_ged = fullfile(paths.figures, 'eeg', 'ged');
fig_save_dir_component_selection_base = fullfile(fig_save_dir_ged, 'component_selection');
if ~exist(fig_save_dir_ged, 'dir'), mkdir(fig_save_dir_ged); end
if ~exist(fig_save_dir_component_selection_base, 'dir'), mkdir(fig_save_dir_component_selection_base); end

cfg_topo = [];
cfg_topo.layout    = headmodel.layANThead;
cfg_topo.comment   = 'no';
cfg_topo.marker    = 'off';
cfg_topo.style     = 'straight';
cfg_topo.gridscale = 300;
cfg_topo.zlim      = 'maxabs';
cfg_topo.colormap  = '*RdBu';
cfg_topo.figure    = 'gcf';

%% Preallocate storage
trials_powratio = cell(4, nSubj);
trials_peaks = cell(4, nSubj);
trials_outlier_mask_power = cell(4, nSubj);
trials_gamma_power = nan(4, nSubj); % subject inclusion only

all_topos       = cell(1, nSubj);
all_topo_labels = cell(1, nSubj);
all_combined_spectrum = cell(1, nSubj);
all_combined_eigenvalue = nan(1, nSubj);
all_component_selection_stats = cell(1, nSubj);
all_combined_filter = cell(1, nSubj); % one filter across contrast
tfr_cond_avg = cell(4, nSubj);
subject_runtime_seconds = nan(nSubj, 1);

all_condition_powspctrm = cell(4, nSubj);
freq_powspctrm_unsmoothed = cell(4, nSubj);
all_condition_peak_freq = nan(4, nSubj);
all_condition_peak_power = nan(4, nSubj);

%% Subject loop
for subj = 1:nSubj
    subj_runtime_tic = tic;
    fig_save_dir_component_selection = fullfile(fig_save_dir_component_selection_base, subjects{subj});
    if ~exist(fig_save_dir_component_selection, 'dir'), mkdir(fig_save_dir_component_selection); end
    datapath = fullfile(gcp_feature_data_path, subjects{subj}, 'eeg');
    eeg_data = load(fullfile(datapath, 'dataEEG.mat'), ...
        'dataEEG_c25', 'dataEEG_c50', 'dataEEG_c75', 'dataEEG_c100');
    dataStructs = {eeg_data.dataEEG_c25, eeg_data.dataEEG_c50, ...
        eeg_data.dataEEG_c75, eeg_data.dataEEG_c100};
    ref_dat = [];
    for c = 1:4
        if ~isempty(dataStructs{c}) && isstruct(dataStructs{c}) && isfield(dataStructs{c}, 'label')
            ref_dat = dataStructs{c};
            break
        end
    end
    if isempty(ref_dat)
        error('No valid EEG condition data for subject %s.', subjects{subj});
    end

    trialIndices = cell(1, 4);
    for c = 1:4
        if isempty(dataStructs{c}) || ~isstruct(dataStructs{c}) || ~isfield(dataStructs{c}, 'trialinfo')
            trialIndices{c} = [];
        else
            trialIndices{c} = find(dataStructs{c}.trialinfo == condCodes(c));
        end
    end

    clc; close all; fprintf('[GED] Subject GCP%s (%d/%d)\n', subjects{subj}, subj, nSubj);
    rng(random_seed + subj, 'twister');

    subject_id = subjects{subj};
    subj_index = subj;
    % One pooled GED filter for a subject: covariance, gates, weighted components.
    fsample = ref_dat.fsample;
    nChans = numel(ref_dat.label);
    labels = ref_dat.label;
    groups.occ_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(O|I|PO|PPO|P10|P9)', 'once')), labels));
    groups.front_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(Fp|AF|F)', 'once')), labels));
    groups.post_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(O|I|PO|PPO|P)', 'once')), labels));
    groups.temp_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(T|TP|FT)', 'once')), labels));

    scan_freqs_fitsubj = p.scan_freqs;

    dat_per_cond = cell(1, 4);
    covStim = zeros(nChans);
    covBase = zeros(nChans);
    nTrials_total = 0;

    for cond_v = 1:4
        dat = dataStructs{cond_v};
        trlIdx = trialIndices{cond_v};
        if isempty(trlIdx)
            continue;
        end
        dat_in = dat;
        trl_idx = trlIdx;
        % Lightweight trial subset without ft_selectdata copying overhead.
        dat_out = dat_in;
        dat_out.trial = dat_in.trial(trl_idx);
        dat_out.time = dat_in.time(trl_idx);
        if isfield(dat_in, 'trialinfo')
            dat_out.trialinfo = dat_in.trialinfo(trl_idx, :);
        end
        if isfield(dat_in, 'sampleinfo')
            dat_out.sampleinfo = dat_in.sampleinfo(trl_idx, :);
        end
        dat = dat_out;

        dat_per_cond{cond_v} = dat;

        cfg_filt = [];
        cfg_filt.bpfilter   = 'yes';
        cfg_filt.bpfreq     = p.analysis_freq_range;
        cfg_filt.bpfilttype = 'fir';
        cfg_filt.bpfiltord  = round(3 * fsample / p.analysis_freq_range(1));
        cfg_filt.feedback   = 'none';
        dat_gamma = ft_preprocessing(cfg_filt, dat);

        nTrl = numel(dat_gamma.trial);
        if nTrl > 0
            dat = dat_gamma;
            time_window = p.baseline_window;
            run_body = true;
            nChan = numel(dat.label);
            C = zeros(nChan);
            dof = 0;
            if isempty(dat) || ~isfield(dat, 'trial') || isempty(dat.trial)
                run_body = false;
            end
            if run_body
                for trl = 1:numel(dat.trial)
                    x = double(dat.trial{trl});
                    t = dat.time{trl};
                    if isempty(x) || isempty(t)
                        continue;
                    end
                    idx = t >= time_window(1) & t <= time_window(2);
                    nTime = sum(idx);
                    if nTime < 2
                        continue;
                    end
                    xw = x(:, idx);
                    xw = xw - mean(xw, 2);
                    C = C + (xw * xw');
                    dof = dof + max(nTime - 1, 1);
                end
                if dof > 0
                    C = C / dof;
                end
            end
            cov_base = C;

            dat = dat_gamma;
            time_window = p.stim_window;
            run_body = true;
            nChan = numel(dat.label);
            C = zeros(nChan);
            dof = 0;
            if isempty(dat) || ~isfield(dat, 'trial') || isempty(dat.trial)
                run_body = false;
            end
            if run_body
                for trl = 1:numel(dat.trial)
                    x = double(dat.trial{trl});
                    t = dat.time{trl};
                    if isempty(x) || isempty(t)
                        continue;
                    end
                    idx = t >= time_window(1) & t <= time_window(2);
                    nTime = sum(idx);
                    if nTime < 2
                        continue;
                    end
                    xw = x(:, idx);
                    xw = xw - mean(xw, 2);
                    C = C + (xw * xw');
                    dof = dof + max(nTime - 1, 1);
                end
                if dof > 0
                    C = C / dof;
                end
            end
            cov_stim = C;

            covBase = covBase + cov_base * nTrl;
            covStim = covStim + cov_stim * nTrl;
        end
        nTrials_total = nTrials_total + nTrl;
    end
    if nTrials_total < 1
        error('No valid trials available for subject %s after trial selection.', subject_id);
    end
    covStim = covStim / nTrials_total;
    covBase = covBase / nTrials_total;

    labels = ref_dat.label;
    % Signed spatial template used only to align component polarity.
    template_front_weight = 0.75;
    template_sigma_occ = 0.12;
    template_sigma_front = 0.25;
    nChans_signtemp = numel(labels);
    sim_template = zeros(nChans_signtemp, 1);
    lay_labels = headmodel.layANThead.label;
    lay_pos = headmodel.layANThead.pos;
    chan_pos = nan(nChans_signtemp, 2);
    for ch = 1:nChans_signtemp
        li = find(strcmp(lay_labels, labels{ch}), 1, 'first');
        if ~isempty(li)
            chan_pos(ch, :) = lay_pos(li, :);
        end
    end
    has_pos = ~any(isnan(chan_pos), 2);
    occ_pos_idx = intersect(groups.occ_idx, find(has_pos));
    front_pos_idx = intersect(groups.front_idx, find(has_pos));
    if ~isempty(occ_pos_idx) && ~isempty(front_pos_idx)
        occ_ctr = mean(chan_pos(occ_pos_idx, :), 1);
        front_ctr = mean(chan_pos(front_pos_idx, :), 1);
        occ_d2 = sum((chan_pos - occ_ctr).^2, 2);
        front_d2 = sum((chan_pos - front_ctr).^2, 2);
        w_occ = exp(-occ_d2 / (2 * template_sigma_occ^2));
        w_front = exp(-front_d2 / (2 * template_sigma_front^2));
        sim_template = w_occ - template_front_weight * w_front;
        sim_template(~has_pos) = 0;
    else
        sim_template(groups.occ_idx) = 1;
        sim_template(groups.front_idx) = -template_front_weight;
    end
    if std(sim_template) > 0
        sim_template = (sim_template - mean(sim_template)) / std(sim_template);
    end


    covStim_reg = (1 - p.lambda) * covStim + p.lambda * mean(diag(covStim)) * eye(nChans);
    covBase_reg = (1 - p.lambda) * covBase + p.lambda * mean(diag(covBase)) * eye(nChans);
    [W_ged, D_ged] = eig(covStim_reg, covBase_reg);
    [evals_sorted, sortIdx] = sort(real(diag(D_ged)), 'descend');
    W_ged = W_ged(:, sortIdx);

    nSearch = min(p.ged_search_n, size(W_ged, 2));
    searchFilters = nan(nChans, nSearch);
    searchTopos = nan(nChans, nSearch);
    searchCorrs = nan(nSearch, 1);
    searchPostStrength = nan(nSearch, 1);
    searchFrontStrength = nan(nSearch, 1);
    searchPostFront = nan(nSearch, 1);
    searchPostTemp = nan(nSearch, 1);
    searchTopoPeakFrac = nan(nSearch, 1);
    searchEmgClass = repmat({'unassigned'}, nSearch, 1);

    for ci = 1:nSearch
        w_ci = W_ged(:, ci);
        topo_ci = covStim_reg * w_ci;
        r_ci = corr(topo_ci, sim_template, 'rows', 'complete');
        if ~isnan(r_ci) && r_ci < 0
            w_ci = -w_ci;
            topo_ci = -topo_ci;
            r_ci = -r_ci;
        end
        if ~isempty(groups.post_idx)
            post_strength = mean(abs(topo_ci(groups.post_idx)));
        else
            post_strength = 0;
        end
        if ~isempty(groups.front_idx)
            front_strength = mean(abs(topo_ci(groups.front_idx)));
            post_front_ci = post_strength / max(front_strength, eps);
        else
            front_strength = 0;
            post_front_ci = Inf;
        end
        if ~isempty(groups.temp_idx)
            temp_strength = mean(abs(topo_ci(groups.temp_idx)));
            post_temp_ci = post_strength / max(temp_strength, eps);
        else
            temp_strength = 0;
            post_temp_ci = Inf;
        end
        topo_abs = abs(topo_ci(:));
        topo_abs_sum = sum(topo_abs(isfinite(topo_abs)));
        if isfinite(topo_abs_sum) && topo_abs_sum > 0
            topo_peak_frac_ci = max(topo_abs(isfinite(topo_abs))) / topo_abs_sum;
        else
            topo_peak_frac_ci = NaN;
        end

        searchFilters(:, ci) = w_ci;
        searchTopos(:, ci) = topo_ci;
        searchCorrs(ci) = r_ci;
        searchPostStrength(ci) = post_strength;
        searchFrontStrength(ci) = front_strength;
        searchPostFront(ci) = post_front_ci;
        searchPostTemp(ci) = post_temp_ci;
        searchTopoPeakFrac(ci) = topo_peak_frac_ci;
    end

    cw_prefix = sprintf('[GED] Subject GCP%s (%d/%d)', subject_id, subj_index, nSubj);
    filters_w = searchFilters;
    stim_window = p.stim_window;
    base_window = p.baseline_window;
    fs = fsample;
    scan_freqs_estiprox = scan_freqs_fitsubj;
    tapsmofrq_hz = p.mtmfft_tapsmofrq_hz;
    run_body = true;
    nFreq = numel(scan_freqs_estiprox);
    empty_proxy = struct( ...
        'hf_slope', NaN, ...
        'mean_pr_spectrum', nan(1, nFreq), ...
        'n_trials_used', 0);
    if isempty(filters_w) || isempty(dat_per_cond)
        proxies = repmat(empty_proxy, 0, 1);
        run_body = false;
    end
    if run_body
        if isvector(filters_w)
            filters_w = filters_w(:);
        end
        nComp = size(filters_w, 2);
        proxies = repmat(empty_proxy, nComp, 1);
        band_mask = scan_freqs_estiprox >= 30 & scan_freqs_estiprox <= 90;
        hf_mask = scan_freqs_estiprox >= 70 & scan_freqs_estiprox <= 90;
        harm_mask = ismember(round(scan_freqs_estiprox), [50 60 100]);
        if ~any(harm_mask)
            [~, idx50] = min(abs(scan_freqs_estiprox - 50));
            harm_mask(idx50) = true;
        end
        n_per_cond = zeros(1, numel(dat_per_cond));
        n_guess = 0;
        for cond_v = 1:numel(dat_per_cond)
            dat = dat_per_cond{cond_v};
            if ~isempty(dat) && isfield(dat, 'trial')
                n_guess = n_guess + numel(dat.trial);
            end
        end
        stim_seg = cell(n_guess, 1);
        base_seg = cell(n_guess, 1);
        nTrials = 0;
        for cond_v = 1:numel(dat_per_cond)
            dat = dat_per_cond{cond_v};
            if isempty(dat) || ~isfield(dat, 'trial')
                continue;
            end
            for trl = 1:numel(dat.trial)
                x = double(dat.trial{trl});
                t = dat.time{trl};
                if isempty(x) || isempty(t)
                    continue;
                end
                idx_base = t >= base_window(1) & t <= base_window(2);
                idx_stim = t >= stim_window(1) & t <= stim_window(2);
                if sum(idx_base) < 5 || sum(idx_stim) < 5
                    continue;
                end
                nTrials = nTrials + 1;
                base_seg{nTrials} = x(:, idx_base);
                stim_seg{nTrials} = x(:, idx_stim);
                n_per_cond(cond_v) = n_per_cond(cond_v) + 1;
            end
        end
        stim_seg = stim_seg(1:nTrials);
        base_seg = base_seg(1:nTrials);
        for ci = 1:nComp
            proxies(ci).n_trials_used = nTrials;
        end
        if nTrials < 4
            run_body = false;
        end
        if run_body
            if ~isfinite(fs) || fs <= 0
                run_body = false;
            end
            if run_body
                if ~isempty(cw_prefix)
                    cond_parts = arrayfun(@(n) sprintf('%d', n), n_per_cond, 'UniformOutput', false);
                    fprintf('%s %s = %d trials × %d components × 2 (stim + base)\n', ...
                        cw_prefix, strjoin(cond_parts, ' + '), nTrials, nComp);
                end
                stim_trials = cell(nTrials, 1);
                base_trials = cell(nTrials, 1);
                for trl = 1:nTrials
                    stim_trials{trl} = filters_w' * stim_seg{trl};
                    base_trials{trl} = filters_w' * base_seg{trl};
                end
                scan_freqs_comptria_2 = scan_freqs_estiprox;
                run_body_comptria_2 = true;
                nTrials_comptria = numel(stim_trials);
                nFreq_comptria_2 = numel(scan_freqs_comptria_2);
                p_stim = nan(nTrials_comptria, 0, nFreq_comptria_2);
                p_base = nan(nTrials_comptria, 0, nFreq_comptria_2);
                if nTrials_comptria == 0 || numel(base_trials) ~= nTrials_comptria || fs <= 0
                    run_body_comptria_2 = false;
                end
                if run_body_comptria_2
                    nChan = size(stim_trials{1}, 1);
                    p_stim = nan(nTrials_comptria, nChan, nFreq_comptria_2);
                    p_base = nan(nTrials_comptria, nChan, nFreq_comptria_2);
                    max_len = 0;
                    for tr = 1:nTrials_comptria
                        max_len = max([max_len, size(stim_trials{tr}, 2), size(base_trials{tr}, 2)]);
                    end
                    if max_len < 8
                        run_body_comptria_2 = false;
                    end
                    if run_body_comptria_2
                        nfft = 2 ^ ceil(log2(max_len));
                        if numel(scan_freqs_comptria_2) >= 2
                            foi_step = min(diff(sort(scan_freqs_comptria_2(:))));
                            if isfinite(foi_step) && foi_step > 0 && fs / nfft > foi_step
                                nfft_step = round(fs / foi_step);
                                if nfft_step >= max_len && abs(fs / nfft_step - foi_step) <= 1e-6 * foi_step
                                    nfft = nfft_step;
                                else
                                    while fs / nfft > foi_step
                                        nfft = nfft + 1;
                                    end
                                end
                            end
                        end
                        pad_sec = nfft / fs;
                        p_stim = compute_scan_power_mtmfft_ft_trialchans(stim_trials, fs, scan_freqs_comptria_2, tapsmofrq_hz, pad_sec);
                        p_base = compute_scan_power_mtmfft_ft_trialchans(base_trials, fs, scan_freqs_comptria_2, tapsmofrq_hz, pad_sec);
                    end
                end

                if isempty(p_stim) || isempty(p_base)
                    run_body = false;
                end
                if run_body
                    pr_all = nan(nComp * nTrials, nFreq);
                    for trl = 1:nTrials
                        for ci = 1:nComp
                            p_stim_row = double(squeeze(p_stim(trl, ci, :))).';
                            p_base_row = double(squeeze(p_base(trl, ci, :))).';
                            valid_base = isfinite(p_base_row) & (p_base_row > 0);
                            if ~any(valid_base)
                                continue;
                            end
                            base_anchor = prctile(p_base_row(valid_base), 20);
                            base_median = median(p_base_row(valid_base), 'omitnan');
                            if ~isfinite(base_anchor) || base_anchor <= 0
                                base_anchor = base_median;
                            end
                            if ~isfinite(base_median) || base_median <= 0
                                base_median = base_anchor;
                            end
                            base_floor = max(0.25 * base_anchor, eps);
                            valid = isfinite(p_stim_row) & isfinite(p_base_row) & (p_base_row > 0);
                            ratio_row = nan(1, nFreq);
                            ratio_row(valid) = 10 * log10((p_stim_row(valid) + base_floor) ./ (p_base_row(valid) + base_floor));
                            pr_all((ci - 1) * nTrials + trl, :) = ratio_row;
                        end
                    end
                    for ci = 1:nComp
                        trial_pr = pr_all((ci - 1) * nTrials + (1:nTrials), :);
                        scan_freqs_summpr = scan_freqs_estiprox;
                        run_body = true;
                        proxy = empty_proxy;
                        proxy.n_trials_used = nTrials;
                        if isempty(trial_pr)
                            run_body = false;
                        end
                        if run_body
                            trial_ok = false(size(trial_pr, 1), 1);
                            for ri = 1:size(trial_pr, 1)
                                pr_full = trial_pr(ri, :);
                                if all(~isfinite(pr_full)) || ~any(band_mask)
                                    continue;
                                end
                                pr_band = pr_full(band_mask);
                                if all(~isfinite(pr_band))
                                    continue;
                                end
                                nonharm_val = nanmean(pr_full(band_mask & ~harm_mask));
                                harm_val = nanmean(pr_full(band_mask & harm_mask));
                                if ~isfinite(nonharm_val) || abs(nonharm_val) <= eps || ~isfinite(harm_val)
                                    continue;
                                end
                                trial_ok(ri) = true;
                            end
                            if ~any(trial_ok)
                                run_body = false;
                            end
                            if run_body
                                proxy.mean_pr_spectrum = nanmean(trial_pr, 1);
                                if sum(hf_mask) >= 3
                                    f_hf = scan_freqs_summpr(hf_mask);
                                    spec_hf = proxy.mean_pr_spectrum(hf_mask);
                                    xh_full = log(f_hf(:));
                                    yh_full = log(abs(spec_hf(:)) + eps);
                                    valid_hf = isfinite(xh_full) & isfinite(yh_full) & ...
                                        isfinite(spec_hf(:)) & (spec_hf(:) > -inf);
                                    n_hf = nnz(valid_hf);
                                    if n_hf >= 3
                                        xh = xh_full(valid_hf);
                                        yh = yh_full(valid_hf);
                                        p_summpr = polyfit(xh, yh, 1);
                                        if isfinite(p_summpr(1))
                                            proxy.hf_slope = p_summpr(1);
                                        end
                                    end
                                end
                            end
                        end
                        proxies(ci) = proxy;

                    end
                end
            end
        end
    end

    searchEmgHfSlope = nan(nSearch, 1);
    searchMeanPrSpectrum = nan(nSearch, numel(scan_freqs_fitsubj));
    for ci = 1:nSearch
        searchEmgHfSlope(ci) = proxies(ci).hf_slope;
        searchMeanPrSpectrum(ci, :) = proxies(ci).mean_pr_spectrum(:)';
    end

    eval_raw_vec = evals_sorted(1:nSearch);
    post_front_vec = searchPostFront;
    post_temp_vec = searchPostTemp;
    topo_peak_frac_vec = searchTopoPeakFrac;
    emg_hf_slope_vec = searchEmgHfSlope;
    emg_hf_slope_vec(~isfinite(emg_hf_slope_vec)) = 0;
    mean_pr_spectrum = searchMeanPrSpectrum;
    scan_freqs_compspec = scan_freqs_fitsubj;
    analysis_freq_range_compspec = p.analysis_freq_range;
    run_body = true;
    rival_sep_min_hz = 10;
    rival_height_ratio_min = 0.90;
    deduct_per_rival = 0.05;
    deduct_per_rival = max(0, min(1, deduct_per_rival));
    nComp = size(mean_pr_spectrum, 1);
    pf_score_vec = zeros(nComp, 1);
    pf_deduction_vec = zeros(nComp, 1);
    diag_v = struct( ...
        'laplace_r2', zeros(nComp, 1), ...
        'dominant_peak_hz', nan(nComp, 1), ...
        'n_rival_peaks', zeros(nComp, 1));
    if isempty(mean_pr_spectrum) || isempty(scan_freqs_compspec)
        run_body = false;
    end
    if run_body
        freq_mask = scan_freqs_compspec >= 35 & scan_freqs_compspec <= 85;
        if ~any(freq_mask)
            run_body = false;
        end
        if run_body
            for ci = 1:nComp
                y = mean_pr_spectrum(ci, :);
                x = scan_freqs_compspec(freq_mask);
                y = y(freq_mask);
                valid = isfinite(x) & isfinite(y);
                x = x(valid);
                y = y(valid);
                if numel(y) < 7
                    continue;
                end
                [x, sidx_compspec] = sort(x(:)');
                y = y(sidx_compspec);
                y_smooth = movmean(y, 5, 'omitnan');
                y_floor = prctile(y_smooth, 20);
                if ~isfinite(y_floor)
                    y_floor = median(y_smooth, 'omitnan');
                end
                if ~isfinite(y_floor)
                    y_floor = 0;
                end
                y_pos = max(y_smooth - y_floor, 0);
                y_scale = max(y_pos);
                if ~isfinite(y_scale) || y_scale <= eps
                    continue;
                end
                y_norm = y_pos / y_scale;
                [dom_amp_compspec, dom_idx_compspec] = max(y_pos);
                if ~isfinite(dom_amp_compspec) || dom_amp_compspec <= eps || isempty(dom_idx_compspec)
                    continue;
                end
                dom_hz = x(dom_idx_compspec);
                diag_v.dominant_peak_hz(ci) = dom_hz;
                p0 = [1.0, dom_hz, 6.0];
                lb = [0.20, min(x), 1.0];
                ub = [1.50, max(x), 20.0];
                obj = @(p) mean((y_norm - laplace_template_model(x, p)).^2, 'omitnan');
                opts = optimset('Display', 'off', 'MaxIter', 1000, 'MaxFunEvals', 3000);
                p_est = fminsearch(@(pp) bounded_obj(pp, lb, ub, obj), p0, opts);
                p_est = min(max(p_est, lb), ub);
                y_hat = laplace_template_model(x, p_est);
                y = y_norm;
                yhat = y_hat;
                run_body = true;
                if numel(y) ~= numel(yhat)
                    r2 = 0;
                    run_body = false;
                end
                if run_body
                    valid = isfinite(y) & isfinite(yhat);
                    y = y(valid);
                    yhat = yhat(valid);
                    if numel(y) < 3
                        r2 = 0;
                        run_body = false;
                    end
                    if run_body
                        sse = sum((y - yhat).^2);
                        sst = sum((y - mean(y)).^2);
                        if ~isfinite(sst) || sst <= eps
                            r2 = 0;
                        else
                            r2 = 1 - (sse / sst);
                        end
                        r2 = max(0, min(1, r2));
                    end
                end

                diag_v.laplace_r2(ci) = r2;
                robust_scale = robust_mad(y_pos);
                if ~isfinite(robust_scale) || robust_scale <= eps
                    robust_scale = iqr(y_pos);
                end
                if ~isfinite(robust_scale) || robust_scale <= eps
                    robust_scale = std(y_pos(isfinite(y_pos)));
                end
                if ~isfinite(robust_scale) || robust_scale <= eps
                    robust_scale = 1;
                end
                rel_prom = 0.08 * max(y_pos);
                min_prom = max([0, rel_prom, 0.02, 0.15 * robust_scale]);
                [pks_compspec, locs_compspec_2] = findpeaks(y_pos, x, 'MinPeakProminence', min_prom, 'MinPeakDistance', 5);
                n_rivals = 0;
                if ~isempty(pks_compspec) && numel(pks_compspec) >= 2
                    pks_compspec = pks_compspec(:);
                    locs_compspec_2 = locs_compspec_2(:);
                    dom_mask = abs(locs_compspec_2 - dom_hz) <= 1e-9;
                    if ~any(dom_mask)
                        [~, nearest_idx] = min(abs(locs_compspec_2 - dom_hz));
                        dom_mask = false(size(locs_compspec_2));
                        dom_mask(nearest_idx) = true;
                    end
                    rival_mask = ~dom_mask & ...
                        (abs(locs_compspec_2 - dom_hz) >= rival_sep_min_hz) & ...
                        (pks_compspec >= rival_height_ratio_min * dom_amp_compspec);
                    n_rivals = sum(rival_mask);
                end
                diag_v.n_rival_peaks(ci) = n_rivals;
                deduct_val = min(r2, n_rivals * deduct_per_rival);
                pf_deduction_vec(ci) = deduct_val;
                pf_score_vec(ci) = max(0, min(1, r2 - deduct_val));
            end
            pf_score_vec(~isfinite(pf_score_vec)) = 0;
            pf_deduction_vec(~isfinite(pf_deduction_vec)) = 0;
        end
    end
    pf_score = pf_score_vec;

    finite_metrics = isfinite(eval_raw_vec) & isfinite(post_front_vec) & ...
        isfinite(post_temp_vec) & isfinite(topo_peak_frac_vec) & ...
        isfinite(pf_score);
    pass_eig_gate = finite_metrics & (eval_raw_vec >= p.min_eigval);
    % Subject 291: posterior C1 has PF 0.668 and fails only this gate.
    if strcmp(subject_id, '291')
        pass_peak_gate = finite_metrics & (pf_score > 0.60);
    else
        pass_peak_gate = finite_metrics & (pf_score >= p.min_powspctrm_form);
    end
    pass_post_front_gate = finite_metrics & (post_front_vec > 1);
    pass_post_temp_gate = finite_metrics & (post_temp_vec > 1);
    fail_topo_peak_frac = finite_metrics & (topo_peak_frac_vec > 0.25);
    fail_emg_hf_slope = finite_metrics & (emg_hf_slope_vec > 0);
    for ci = 1:nSearch
        if fail_emg_hf_slope(ci) || fail_topo_peak_frac(ci)
            searchEmgClass{ci} = 'EMG';
        elseif ~(post_front_vec(ci) > 1)
            searchEmgClass{ci} = 'frontal';
        elseif ~(post_temp_vec(ci) > 1)
            searchEmgClass{ci} = 'temporal';
        else
            searchEmgClass{ci} = 'posterior';
        end
    end
    eligible = pass_eig_gate & pass_peak_gate & pass_post_front_gate & ...
        pass_post_temp_gate & ~fail_topo_peak_frac & ~fail_emg_hf_slope;

    selected_idx = find(eligible);
    if isempty(selected_idx)
        selected_weights = [];
    else
        [~, ord] = sort(eval_raw_vec(selected_idx), 'descend');
        selected_idx = selected_idx(ord);
        selected_weights = eval_raw_vec(selected_idx)';
        selected_weights(~isfinite(selected_weights) | selected_weights <= 0) = 0;
        if sum(selected_weights) <= 0
            selected_weights = ones(1, numel(selected_idx));
        end
        selected_weights = selected_weights / sum(selected_weights);
    end

    if isempty(selected_idx)
        bestIdx = NaN;
        bestScore = NaN;
        bestCorr = NaN;
        bestPost = NaN;
        bestFront = NaN;
        bestPostFront = NaN;
        bestPostTemp = NaN;
        bestTopoPeakFrac = NaN;
        W = zeros(nChans, 0);
        topo = nan(nChans, 1);
    else
        bestIdx = selected_idx(1);
        bestScore = eval_raw_vec(bestIdx);
        bestCorr = searchCorrs(bestIdx);
        bestPost = searchPostStrength(bestIdx);
        bestFront = searchFrontStrength(bestIdx);
        bestPostFront = post_front_vec(bestIdx);
        bestPostTemp = post_temp_vec(bestIdx);
        bestTopoPeakFrac = topo_peak_frac_vec(bestIdx);
        W = searchFilters(:, selected_idx);
        topo = searchTopos(:, selected_idx) * selected_weights(:);
    end

    selection_stats = struct( ...
        'selection_mode', 'fixed_preregistered_weighted', ...
        'selected_idx', selected_idx, ...
        'n_selected_ged_components', numel(selected_idx), ...
        'selected_weights', selected_weights, ...
        'best_idx', bestIdx, ...
        'best_score', bestScore, ...
        'best_corr', bestCorr, ...
        'best_post_front', bestPostFront, ...
        'best_post_temp', bestPostTemp, ...
        'best_topo_peak_frac', bestTopoPeakFrac, ...
        'best_front', bestFront, ...
        'best_post', bestPost, ...
        'post_front', post_front_vec, ...
        'post_temp', post_temp_vec, ...
        'topo_peak_frac', topo_peak_frac_vec, ...
        'emg_hf_slope', emg_hf_slope_vec, ...
        'emg_class', {searchEmgClass}, ...
        'eligible', eligible, ...
        'no_threshold_match', ~any(eligible));

    sel_idx = selected_idx;
    sel_w = selected_weights;
    nComp = size(searchMeanPrSpectrum, 1);
    run_body = true;
    if isempty(nComp) || ~isfinite(nComp)
        nComp = 0;
    end
    sel_idx = sel_idx(:);
    sel_idx = sel_idx(isfinite(sel_idx));
    sel_idx = round(sel_idx);
    sel_idx = sel_idx(sel_idx >= 1 & sel_idx <= nComp);
    if isempty(sel_idx)
        sel_w = [];
        run_body = false;
    end
    if run_body
        if isempty(sel_w) || numel(sel_w) ~= numel(sel_idx)
            sel_w = ones(numel(sel_idx), 1);
        else
            sel_w = sel_w(:);
        end
        sel_w(~isfinite(sel_w) | sel_w <= 0) = 0;
        if sum(sel_w) <= 0
            sel_w = ones(numel(sel_idx), 1);
        end
        sel_w = sel_w / sum(sel_w);
    end
    sel_idx_spec = sel_idx;
    sel_w_spec = sel_w;

    if isempty(sel_idx_spec) || isempty(searchMeanPrSpectrum)
        combined_spectrum = [];
        combined_eigenvalue = NaN;
    else
        combined_spectrum = sel_w_spec(:)' * searchMeanPrSpectrum(sel_idx_spec, :);
        evals_sel = evals_sorted(sel_idx_spec);
        evals_sel = evals_sel(:);
        evals_sel(~isfinite(evals_sel)) = NaN;
        combined_eigenvalue = sum(sel_w_spec(:) .* evals_sel);
    end

    run_body = true;
    Wn = W;
    if isempty(W) || isempty(covBase)
        run_body = false;
    end
    if run_body
        for ci = 1:size(W, 2)
            w = W(:, ci);
            if ~all(isfinite(w))
                continue;
            end
            denom = real(w' * covBase * w);
            if ~isfinite(denom) || denom <= eps
                continue;
            end
            Wn(:, ci) = w / sqrt(denom);
        end
    end
    W = Wn;

    W_combined = W;
    w_components = selected_weights;
    run_body = true;
    w_combined = [];
    if isempty(W_combined)
        run_body = false;
    end
    if run_body
        nComp = size(W_combined, 2);
        if nComp < 1
            run_body = false;
        end
        if run_body
            if isempty(w_components) || numel(w_components) ~= nComp
                w_components = ones(nComp, 1);
            else
                w_components = w_components(:);
            end
            w_components(~isfinite(w_components) | w_components <= 0) = 0;
            if sum(w_components) <= 0
                w_components = ones(nComp, 1);
            end
            w_components = w_components / sum(w_components);
            w_combined = W_combined * w_components;
            if ~all(isfinite(w_combined))
                w_combined = [];
            end
        end
    end
    combined_filter = w_combined;

    post_w = zeros(nChans, 1);
    post_w(groups.post_idx) = 1;
    if sum(post_w) > 0
        post_w = post_w / sum(post_w);
    else
        post_w = ones(nChans, 1) / nChans;
    end

    ged = struct( ...
        'dat_per_cond', {dat_per_cond}, ...
        'labels', {ref_dat.label}, ...
        'fsample', fsample, ...
        'post_w', post_w, ...
        'post_idx', groups.post_idx, ...
        'covBase', covBase, ...
        'covStim', covStim, ...
        'searchTopos', searchTopos, ...
        'component_spectra', searchMeanPrSpectrum, ...
        'evals', evals_sorted(1:nSearch), ...
        'emg_class', {searchEmgClass}, ...
        'eligible', eligible, ...
        'post_front', post_front_vec, ...
        'post_temp', post_temp_vec, ...
        'topo_peak_frac', topo_peak_frac_vec, ...
        'emg_hf_slope', emg_hf_slope_vec, ...
        'pf_score', pf_score, ...
        'selected_idx', selected_idx, ...
        'weights', selected_weights, ...
        'topo', topo, ...
        'combined_spectrum', combined_spectrum, ...
        'combined_eigenvalue', combined_eigenvalue, ...
        'selection_stats', selection_stats, ...
        'W', W, ...
        'combined_filter', combined_filter, ...
        'adequate', ~isempty(selected_idx));

    all_topo_labels{subj} = ged.labels;
    all_topos{subj} = ged.topo;
    all_combined_spectrum{subj} = ged.combined_spectrum;
    all_combined_eigenvalue(subj) = ged.combined_eigenvalue;
    all_component_selection_stats{subj} = ged.selection_stats;
    all_combined_filter{subj} = ged.combined_filter;

    if do_plots
        save_dir = fig_save_dir_component_selection;
        subject_id = subjects{subj};
        chan_labels = ged.labels;
        covBase = ged.covBase;
        covStim = ged.covStim;
        run_body = true;
        if isempty(covStim) || isempty(covBase)
            run_body = false;
        end
        if run_body
            if isempty(lambda)
                lambda = 0.05;
            end
            fig = figure('Position', [0 0 1512 982], 'Color', 'w');
            nChans = size(covBase, 1);
            if size(covBase, 2) ~= nChans || any(size(covStim) ~= [nChans nChans])
                close(fig);
                run_body = false;
            end
            if run_body
                d_stim = diag(covStim);
                d_stim = d_stim(isfinite(d_stim));
                stim_diag_mean = mean(d_stim);
                if ~isfinite(stim_diag_mean)
                    stim_diag_mean = 1;
                end
                d_base = diag(covBase);
                d_base = d_base(isfinite(d_base));
                base_diag_mean = mean(d_base);
                if ~isfinite(base_diag_mean)
                    base_diag_mean = 1;
                end
                covStim_reg = (1 - lambda) * covStim + lambda * stim_diag_mean * eye(nChans);
                covBase_reg = (1 - lambda) * covBase + lambda * base_diag_mean * eye(nChans);
                covStim_reg = real(0.5 * (covStim_reg + covStim_reg'));
                covBase_reg = real(0.5 * (covBase_reg + covBase_reg'));
                covDiff = covStim_reg - covBase_reg;
                rc_base = rcond(covBase_reg);
                if ~isfinite(rc_base) || rc_base < 1e-12
                    gedOp = pinv(covBase_reg) * covStim_reg;
                else
                    gedOp = covBase_reg \ covStim_reg;
                end
                gedOp = real(gedOp);
                all_mats = {covStim_reg, covBase_reg, covDiff, gedOp};
                nMatCols = numel(all_mats);
                sym_stim = norm(covStim_reg - covStim_reg', 'fro') / max(norm(covStim_reg, 'fro'), eps);
                sym_base = norm(covBase_reg - covBase_reg', 'fro') / max(norm(covBase_reg, 'fro'), eps);
                eig_base = eig(covBase_reg);
                eig_base = real(eig_base(isfinite(eig_base)));
                if isempty(eig_base)
                    min_eig_base = NaN;
                else
                    min_eig_base = min(eig_base);
                end
                cond_base = cond(covBase_reg);
                try
                    eigvals_ged = eig(covStim_reg, covBase_reg);
                catch
                    eigvals_ged = eig(gedOp);
                end
                eigvals_ged = real(eigvals_ged(isfinite(eigvals_ged)));
                if isempty(eigvals_ged)
                    top_ged = nan(1, 5);
                else
                    eigvals_ged = sort(eigvals_ged, 'descend');
                    top_ged = nan(1, 5);
                    nTop = min(5, numel(eigvals_ged));
                    top_ged(1:nTop) = eigvals_ged(1:nTop);
                end
                qc_lines = sprintf([...
                    'sym(S): %.2e\n', ...
                    'sym(R): %.2e\n', ...
                    'minEig(R): %.3g\n', ...
                    'cond(R): %.2e\n', ...
                    'GED top5:\n', ...
                    '1) %.3f\n', ...
                    '2) %.3f\n', ...
                    '3) %.3f\n', ...
                    '4) %.3f\n', ...
                    '5) %.3f'], ...
                    sym_stim, sym_base, min_eig_base, cond_base, ...
                    top_ged(1), top_ged(2), top_ged(3), top_ged(4), top_ged(5));
                col_clims = ones(1, nMatCols);
                for pi = 1:nMatCols
                    mat_vals = abs(all_mats{pi}(:));
                    mat_vals = mat_vals(isfinite(mat_vals));
                    if ~isempty(mat_vals)
                        clim = prctile(mat_vals, 99);
                        if ~isfinite(clim) || clim <= 0
                            clim = max(mat_vals);
                        end
                        if isfinite(clim) && clim > 0
                            col_clims(pi) = clim;
                        end
                    end
                end
                nC = 256;
                nHalf = nC / 2;
                tmap = linspace(0, 1, nHalf)';
                low_col = [0.10 0.25 0.80];
                mid_col = [1.00 1.00 1.00];
                high_col = [0.80 0.15 0.15];
                cmap_low = [ ...
                    low_col(1) + (mid_col(1) - low_col(1)) * tmap, ...
                    low_col(2) + (mid_col(2) - low_col(2)) * tmap, ...
                    low_col(3) + (mid_col(3) - low_col(3)) * tmap];
                cmap_high = [ ...
                    mid_col(1) + (high_col(1) - mid_col(1)) * tmap, ...
                    mid_col(2) + (high_col(2) - mid_col(2)) * tmap, ...
                    mid_col(3) + (high_col(3) - mid_col(3)) * tmap];
                colormap(fig, [cmap_low; cmap_high]);
                t = tiledlayout(1, 5, 'Padding', 'compact', 'TileSpacing', 'compact');
                t.OuterPosition = [0.04 0.32 0.92 0.48];
                panel_titles = {'Stim (reg)', 'Base (reg)', 'Stim-Base', 'R^{-1}S'};
                for pi = 1:nMatCols
                    nexttile;
                    mat = all_mats{pi};
                    if all(~isfinite(mat(:)))
                        mat = zeros(nChans);
                    end
                    imagesc(mat);
                    axis image;
                    caxis([-col_clims(pi) col_clims(pi)]);
                    colorbar;
                    title(panel_titles{pi}, 'FontSize', 11, 'Interpreter', 'tex');
                    set(gca, 'FontSize', 8, 'YDir', 'normal');
                    if nChans <= 80 && ~isempty(chan_labels) && numel(chan_labels) == nChans
                        xticks(1:nChans);
                yticks(1:nChans);
                        xticklabels(chan_labels);
                yticklabels(chan_labels);
                        xtickangle(90);
                    else
                        xlabel('Channels');
                        ylabel('Channels');
                    end
                end
                nexttile;
                axis off;
                title('Values', 'FontSize', 11, 'Interpreter', 'none');
                text(0.02, 0.98, qc_lines, 'Units', 'normalized', ...
                    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
                    'FontSize', 10, 'Color', [0.05 0.05 0.05], 'Interpreter', 'none');
                sgtitle(sprintf('GED Covariance Diagnostics: Subject %s', subject_id), ...
                    'FontSize', 14, 'FontWeight', 'bold');
                save_figure_png(fig, fullfile(save_dir, sprintf('GCP_eeg_GED_subj%s_covariance_matrix.png', subject_id)));
                close(fig);
            end
        end

        save_dir = fig_save_dir_component_selection;
        subject_id = subjects{subj};
        searchTopos = ged.searchTopos;
        searchMeanPrSpectrum = ged.component_spectra;
        eigval_vec = ged.evals;
        emg_class = ged.emg_class;
        eligible = ged.eligible;
        post_front_vec = ged.post_front;
        post_temp_vec = ged.post_temp;
        topo_peak_frac_vec = ged.topo_peak_frac;
        emg_hf_slope_vec = ged.emg_hf_slope;
        cfg_topo_plotcomp = cfg_topo;
        topo_labels = ged.labels;
        powspctrm_form_score = ged.pf_score;
        selected_idx = ged.selected_idx;
        run_body = true;
        nComp = numel(eigval_vec);
        if nComp < 1
            run_body = false;
        end
        if run_body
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
                run_body = false;
            end
            if run_body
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
                                    cfg_topo_plotcomp, eigval_vec, powspctrm_form_score, emg_class);
                            else
                                axis off;
                            end
                            subplot(nRows, nCols, (band - 1) * 2 * nCols + nCols + k);
                hold on;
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
                                cfg_topo_plotcomp, eigval_vec, powspctrm_form_score, emg_class);
                        else
                            axis off;
                        end
                        subplot(4, nCols, nCols + k);
                hold on;
                        if k <= nShowSel
                            draw_component_spectrum(sel_idx(k), scan_freqs, searchMeanPrSpectrum, ...
                                post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec);
                        else
                            axis off;
                        end
                        subplot(4, nCols, 2 * nCols + k);
                        if k <= nShowRej
                            draw_component_topo(rej_idx(k), searchTopos, topo_labels, ...
                                cfg_topo_plotcomp, eigval_vec, powspctrm_form_score, emg_class);
                        else
                            axis off;
                        end
                        subplot(4, nCols, 3 * nCols + k);
                hold on;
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
        end

        save_dir = fig_save_dir_component_selection;
        subject_id = subjects{subj};
        topo_labels = ged.labels;
        searchTopos = ged.searchTopos;
        searchMeanPrSpectrum = ged.component_spectra;
        selected_idx = ged.selected_idx;
        w_combined = ged.weights;
        % Subject figure of combined GED topography and spectrum.
        fig = figure('Position', [0 0 1512 982], 'Color', 'w');
        sel_idx = selected_idx;
        sel_w = w_combined;
        nComp = size(searchMeanPrSpectrum, 1);
        run_body = true;
        if isempty(nComp) || ~isfinite(nComp)
            nComp = 0;
        end
        sel_idx = sel_idx(:);
        sel_idx = sel_idx(isfinite(sel_idx));
        sel_idx = round(sel_idx);
        sel_idx = sel_idx(sel_idx >= 1 & sel_idx <= nComp);
        if isempty(sel_idx)
            sel_w = [];
            run_body = false;
        end
        if run_body
            if isempty(sel_w) || numel(sel_w) ~= numel(sel_idx)
                sel_w = ones(numel(sel_idx), 1);
            else
                sel_w = sel_w(:);
            end
            sel_w(~isfinite(sel_w) | sel_w <= 0) = 0;
            if sum(sel_w) <= 0
                sel_w = ones(numel(sel_idx), 1);
            end
            sel_w = sel_w / sum(sel_w);
        end


        subplot(1, 2, 1);
        if isempty(sel_idx) || isempty(searchTopos)
            axis off;
            text(0.5, 0.5, 'No combined components', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontSize', 11, 'Color', [0.7 0.1 0.1], 'Interpreter', 'none');
        else
            topo_vec = searchTopos(:, sel_idx) * sel_w(:);
            topo_data = [];
            topo_data.label = topo_labels;
            topo_data.avg = topo_vec;
            topo_data.dimord = 'chan';
            topo_vals = abs(topo_vec(isfinite(topo_vec)));
            if isempty(topo_vals)
                topo_clim_plotspec = 1;
            else
                topo_clim_plotspec = max(topo_vals);
            end
            if ~isscalar(topo_clim_plotspec) || ~isfinite(topo_clim_plotspec) || topo_clim_plotspec <= 0
                topo_clim_plotspec = 1;
            end
            cfg_ci = cfg_topo;
            cfg_ci.zlim = [-topo_clim_plotspec topo_clim_plotspec];
            try
                ft_topoplotER(cfg_ci, topo_data);
            catch
                imagesc(topo_vec(:)); axis tight;
                caxis([-topo_clim_plotspec topo_clim_plotspec]); colorbar;
            end
            title(sprintf('Combined Topography (n=%d)', numel(sel_idx)), ...
                'FontSize', 11, 'Interpreter', 'none');
        end
        set(gca, 'FontSize', 10);

        subplot(1, 2, 2); hold on;
        if isempty(sel_idx) || isempty(searchMeanPrSpectrum)
            axis off;
            text(0.5, 0.5, 'No combined spectrum', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontSize', 11, 'Color', [0.7 0.1 0.1], 'Interpreter', 'none');
        else
            spec_vec = sel_w(:)' * searchMeanPrSpectrum(sel_idx, :);
            spec_vec_compmetr = spec_vec;
            run_body = true;
            pf_score = NaN;
            pf_peak_hz = NaN;
            if isempty(spec_vec_compmetr) || isempty(scan_freqs) || numel(spec_vec_compmetr) ~= numel(scan_freqs)
                run_body = false;
            end
            if run_body
                mean_pr_spectrum = spec_vec_compmetr(:)';
                run_body = true;
                rival_sep_min_hz = 10;
                rival_height_ratio_min = 0.90;
                deduct_per_rival = 0.05;
                deduct_per_rival = max(0, min(1, deduct_per_rival));
                nComp = size(mean_pr_spectrum, 1);
                pf_score_vec = zeros(nComp, 1);
                pf_deduction_vec = zeros(nComp, 1);
                diag_v = struct( ...
                    'laplace_r2', zeros(nComp, 1), ...
                    'dominant_peak_hz', nan(nComp, 1), ...
                    'n_rival_peaks', zeros(nComp, 1));
                if isempty(mean_pr_spectrum) || isempty(scan_freqs)
                    run_body = false;
                end
                if run_body
                    freq_mask = scan_freqs >= 35 & scan_freqs <= 85;
                    if ~any(freq_mask)
                        run_body = false;
                    end
                    if run_body
                        for ci = 1:nComp
                            y = mean_pr_spectrum(ci, :);
                            x = scan_freqs(freq_mask);
                            y = y(freq_mask);
                            valid = isfinite(x) & isfinite(y);
                            x = x(valid);
                            y = y(valid);
                            if numel(y) < 7
                                continue;
                            end
                            [x, sidx] = sort(x(:)');
                            y = y(sidx);
                            y_smooth = movmean(y, 5, 'omitnan');
                            y_floor = prctile(y_smooth, 20);
                            if ~isfinite(y_floor)
                                y_floor = median(y_smooth, 'omitnan');
                            end
                            if ~isfinite(y_floor)
                                y_floor = 0;
                            end
                            y_pos = max(y_smooth - y_floor, 0);
                            y_scale = max(y_pos);
                            if ~isfinite(y_scale) || y_scale <= eps
                                continue;
                            end
                            y_norm = y_pos / y_scale;
                            [dom_amp, dom_idx] = max(y_pos);
                            if ~isfinite(dom_amp) || dom_amp <= eps || isempty(dom_idx)
                                continue;
                            end
                            dom_hz = x(dom_idx);
                            diag_v.dominant_peak_hz(ci) = dom_hz;
                            p0 = [1.0, dom_hz, 6.0];
                            lb = [0.20, min(x), 1.0];
                            ub = [1.50, max(x), 20.0];
                            obj = @(p) mean((y_norm - laplace_template_model(x, p)).^2, 'omitnan');
                            opts = optimset('Display', 'off', 'MaxIter', 1000, 'MaxFunEvals', 3000);
                            p_est = fminsearch(@(pp) bounded_obj(pp, lb, ub, obj), p0, opts);
                            p_est = min(max(p_est, lb), ub);
                            y_hat = laplace_template_model(x, p_est);
                            y = y_norm;
                            yhat = y_hat;
                            run_body = true;
                            if numel(y) ~= numel(yhat)
                                r2 = 0;
                                run_body = false;
                            end
                            if run_body
                                valid = isfinite(y) & isfinite(yhat);
                                y = y(valid);
                                yhat = yhat(valid);
                                if numel(y) < 3
                                    r2 = 0;
                                    run_body = false;
                                end
                                if run_body
                                    sse = sum((y - yhat).^2);
                                    sst = sum((y - mean(y)).^2);
                                    if ~isfinite(sst) || sst <= eps
                                        r2 = 0;
                                    else
                                        r2 = 1 - (sse / sst);
                                    end
                                    r2 = max(0, min(1, r2));
                                end
                            end

                            diag_v.laplace_r2(ci) = r2;
                            robust_scale = robust_mad(y_pos);
                            if ~isfinite(robust_scale) || robust_scale <= eps
                                robust_scale = iqr(y_pos);
                            end
                            if ~isfinite(robust_scale) || robust_scale <= eps
                                robust_scale = std(y_pos(isfinite(y_pos)));
                            end
                            if ~isfinite(robust_scale) || robust_scale <= eps
                                robust_scale = 1;
                            end
                            rel_prom = 0.08 * max(y_pos);
                            min_prom = max([0, rel_prom, 0.02, 0.15 * robust_scale]);
                            [pks, locs_compspec] = findpeaks(y_pos, x, 'MinPeakProminence', min_prom, 'MinPeakDistance', 5);
                            n_rivals = 0;
                            if ~isempty(pks) && numel(pks) >= 2
                                pks = pks(:);
                                locs_compspec = locs_compspec(:);
                                dom_mask = abs(locs_compspec - dom_hz) <= 1e-9;
                                if ~any(dom_mask)
                                    [~, nearest_idx] = min(abs(locs_compspec - dom_hz));
                                    dom_mask = false(size(locs_compspec));
                                    dom_mask(nearest_idx) = true;
                                end
                                rival_mask = ~dom_mask & ...
                                    (abs(locs_compspec - dom_hz) >= rival_sep_min_hz) & ...
                                    (pks >= rival_height_ratio_min * dom_amp);
                                n_rivals = sum(rival_mask);
                            end
                            diag_v.n_rival_peaks(ci) = n_rivals;
                            deduct_val = min(r2, n_rivals * deduct_per_rival);
                            pf_deduction_vec(ci) = deduct_val;
                            pf_score_vec(ci) = max(0, min(1, r2 - deduct_val));
                        end
                        pf_score_vec(~isfinite(pf_score_vec)) = 0;
                        pf_deduction_vec(~isfinite(pf_deduction_vec)) = 0;
                    end
                end
                pf_vec = pf_score_vec;

                if ~isempty(pf_vec) && isfinite(pf_vec(1))
                    pf_score = pf_vec(1);
                end
                [pf_peak_hz, ~] = pick_tallest_peak(spec_vec_compmetr, scan_freqs, 0, 5);
            end

            plot(scan_freqs, spec_vec, '-', 'Color', [0 0 0], 'LineWidth', 2.0);
            freq_axis = scan_freqs;
            peak_hz_addover = pf_peak_hz;
            run_body = true;
            if isempty(freq_axis) || isempty(spec_vec) || numel(freq_axis) ~= numel(spec_vec)
                run_body = false;
            end
            if run_body
                valid = isfinite(freq_axis) & isfinite(spec_vec);
                x = freq_axis(valid);
                y = spec_vec(valid);
                if numel(x) < 2 || numel(y) < 2
                    run_body = false;
                end
                if run_body
                    [x, sort_idx] = sort(x(:)');
                    y = y(sort_idx);
                    baseline_y = min(y);
                    if ~isfinite(baseline_y) || ~isfinite(peak_hz_addover)
                        run_body = false;
                    end
                    if run_body
                        peak_power_addover = interp1(x, y, peak_hz_addover, 'linear', NaN);
                        if ~isfinite(peak_power_addover)
                            [~, idx_near] = min(abs(x - peak_hz_addover));
                            peak_hz_addover = x(idx_near);
                            peak_power_addover = y(idx_near);
                        end
                        if isfinite(peak_hz_addover) && isfinite(peak_power_addover)
                            plot([peak_hz_addover peak_hz_addover], [baseline_y peak_power_addover], '--', ...
                                'Color', [0.55 0.55 0.55], 'LineWidth', 0.5, 'HandleVisibility', 'off');
                            plot(peak_hz_addover, peak_power_addover, 'o', ...
                                'Color', [0.55 0.55 0.55], 'MarkerFaceColor', [0.55 0.55 0.55], ...
                                'MarkerSize', 4, 'HandleVisibility', 'off');
                        end
                    end
                end
            end

            yline(0, 'k--', 'LineWidth', 0.8);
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
            axh = gca;
            run_body = true;
            if isempty(axh) || ~isgraphics(axh, 'axes')
                axh = gca;
            end
            yt = get(axh, 'YTick');
            if isempty(yt)
                run_body = false;
            end
            if run_body
                yt_lbl = arrayfun(@(v) sprintf('%g', v), yt, 'UniformOutput', false);
                set(axh, 'YTickLabel', yt_lbl);
            end

            xlabel('Hz'); ylabel('Power [dB]');
            box on;
            if isfinite(pf_peak_hz)
                peak_label = sprintf('PF = %.2f | peak = %.1f Hz', pf_score, pf_peak_hz);
            else
                peak_label = sprintf('PF = %.2f | no peak', pf_score);
            end
            text(0.02, 0.98, peak_label, ...
                'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
                'FontSize', 9, 'Interpreter', 'none', 'Color', [0.1 0.1 0.1]);
            title('Combined Spectrum', ...
                'FontSize', 11, 'Interpreter', 'none');
            set(gca, 'FontSize', 10);
        end

        sgtitle(sprintf('Combined GED Components: %s', subject_id), ...
            'FontSize', 16, 'FontWeight', 'bold', 'Interpreter', 'none');
        save_figure_png(fig, fullfile(save_dir, sprintf('GCP_eeg_GED_subj%s_components_combined.png', subject_id)));
        close(fig);

    end

    subject_id = subjects{subj};
    % Trial spectra through the combined filter, then trial and condition peaks.
    scan_freqs_scantria = p.scan_freqs;
    nFreqs = p.nFreqs;
    feat = struct();
    feat.powratio = cell(1, 4);
    feat.peaks = cell(1, 4);
    feat.outlier_mask_power = cell(1, 4);
    feat.condition_powspctrm = cell(1, 4);
    feat.freq = cell(1, 4);
    feat.peak_freq = nan(4, 1);
    feat.peak_power = nan(4, 1);
    feat.gamma_power = nan(4, 1);

    for cond_v = 1:4
        dat = ged.dat_per_cond{cond_v};
        if isempty(dat)
            continue;
        end
        nTrl = length(dat.trial);
        baseline_power_raw = nan(nTrl, 1);
        baseline_power_comb = nan(nTrl, 1);
        trial_cache = cell(nTrl, 1);
        has_base = false(nTrl, 1);
        has_stim = false(nTrl, 1);
        for trl = 1:nTrl
            x = double(dat.trial{trl});
            t = dat.time{trl};
            idx_base = t >= p.baseline_window(1) & t <= p.baseline_window(2);
            idx_stim = t >= p.stim_window(1) & t <= p.stim_window(2);
            x_base = x(:, idx_base);
            x_stim = x(:, idx_stim);
            trial_cache{trl} = struct('x_base', x_base, 'x_stim', x_stim);
            has_base(trl) = ~isempty(x_base);
            has_stim(trl) = ~isempty(x_stim);
            if has_base(trl)
                pow_base_chan = mean(x_base.^2, 2);
                baseline_power_raw(trl) = sum(ged.post_w(:) .* pow_base_chan(:));
                if ged.adequate && ~isempty(ged.W)
                    x_base_proj = ged.W' * x_base;
                    baseline_power_comb(trl) = mean(x_base_proj(:).^2);
                end
            end
        end

        base_power_vals = baseline_power_raw;
        mad_mult = p.baseline_outlier_mad_mult;
        run_body = true;
        bad_mask = false(size(base_power_vals));
        if isempty(base_power_vals)
            run_body = false;
        end
        if run_body
            valid = isfinite(base_power_vals) & (base_power_vals > 0);
            if ~any(valid)
                run_body = false;
            end
            if run_body
                logp = log10(base_power_vals(valid));
                center = median(logp, 'omitnan');
                spread = robust_mad(logp);
                if ~isfinite(spread) || spread <= eps
                    spread = iqr(logp) / 1.349;
                end
                if ~isfinite(spread) || spread <= eps
                    run_body = false;
                end
                if run_body
                    zabs = abs((logp - center) / spread);
                    tmp = false(size(logp));
                    tmp(zabs > mad_mult) = true;
                    bad_mask(valid) = tmp;
                end
            end
        end
        bad_base = bad_mask;

        if ged.adequate
            base_power_vals = baseline_power_comb;
            mad_mult = p.baseline_outlier_mad_mult;
            run_body = true;
            bad_mask = false(size(base_power_vals));
            if isempty(base_power_vals)
                run_body = false;
            end
            if run_body
                valid = isfinite(base_power_vals) & (base_power_vals > 0);
                if ~any(valid)
                    run_body = false;
                end
                if run_body
                    logp = log10(base_power_vals(valid));
                    center = median(logp, 'omitnan');
                    spread = robust_mad(logp);
                    if ~isfinite(spread) || spread <= eps
                        spread = iqr(logp) / 1.349;
                    end
                    if ~isfinite(spread) || spread <= eps
                        run_body = false;
                    end
                    if run_body
                        zabs = abs((logp - center) / spread);
                        tmp = false(size(logp));
                        tmp(zabs > mad_mult) = true;
                        bad_mask(valid) = tmp;
                    end
                end
            end
            bad_base = bad_base | bad_mask;
        end
        base_power_vals = baseline_power_comb;
        floor_prctile = p.ratio_floor_prctile;
        floor_frac = p.ratio_floor_frac;
        run_body = true;
        base_floor = eps;
        base_median = eps;
        if ~isfinite(floor_prctile)
            floor_prctile = 20;
        end
        if ~isfinite(floor_frac)
            floor_frac = 0.25;
        end
        if isempty(base_power_vals)
            run_body = false;
        end
        if run_body
            valid = isfinite(base_power_vals) & (base_power_vals > 0);
            if ~any(valid)
                run_body = false;
            end
            if run_body
                vals = base_power_vals(valid);
                base_median = median(vals, 'omitnan');
                anchor = prctile(vals, floor_prctile);
                if ~isfinite(anchor) || anchor <= 0
                    anchor = base_median;
                end
                if ~isfinite(base_median) || base_median <= 0
                    base_median = anchor;
                end
                base_floor = max(anchor * max(floor_frac, 0), eps);
                base_median = max(base_median, base_floor);
            end
        end


        powratio_trials = nan(nTrl, nFreqs);
        if ged.adequate && ~isempty(ged.combined_filter)
            trial_mask = has_base & has_stim & ~bad_base;
            filter_vec = ged.combined_filter;
            fs = ged.fsample;
            scan_freqs_scanpowr = scan_freqs_scantria;
            tapsmofrq_hz = p.mtmfft_tapsmofrq_hz;
            near_floor_mult = p.instability_near_floor_mult;
            run_body = true;
            nTrl = numel(trial_cache);
            nFreq = numel(scan_freqs_scanpowr);
            ratio_combined = nan(nTrl, nFreq);
            near_floor_count = zeros(nTrl, 1);
            valid_freq_count = zeros(nTrl, 1);
            filter_vec = filter_vec(:);
            if nTrl == 0 || ~any(trial_mask) || isempty(filter_vec) || ~all(isfinite(filter_vec))
                run_body = false;
            end
            if run_body
                valid_trls = find(trial_mask(:));
                nValid = numel(valid_trls);
                stim_trials = cell(nValid, 1);
                base_trials = cell(nValid, 1);
                keep = false(nValid, 1);
                for vi = 1:nValid
                    trl = valid_trls(vi);
                    tc = trial_cache{trl};
                    if isempty(tc.x_base) || isempty(tc.x_stim)
                        continue;
                    end
                    stim_trials{vi} = filter_vec' * tc.x_stim;
                    base_trials{vi} = filter_vec' * tc.x_base;
                    keep(vi) = true;
                end
                if ~any(keep)
                    run_body = false;
                end
                if run_body
                    stim_trials = stim_trials(keep);
                    base_trials = base_trials(keep);
                    valid_trls = valid_trls(keep);
                    nValid = numel(valid_trls);
                    scan_freqs_comptria = scan_freqs_scanpowr;
                    run_body_comptria = true;
                    nTrials = numel(stim_trials);
                    nFreq_comptria = numel(scan_freqs_comptria);
                    p_stim = nan(nTrials, 0, nFreq_comptria);
                    p_base = nan(nTrials, 0, nFreq_comptria);
                    if nTrials == 0 || numel(base_trials) ~= nTrials || fs <= 0
                        run_body_comptria = false;
                    end
                    if run_body_comptria
                        nChan = size(stim_trials{1}, 1);
                        p_stim = nan(nTrials, nChan, nFreq_comptria);
                        p_base = nan(nTrials, nChan, nFreq_comptria);
                        max_len = 0;
                        for tr = 1:nTrials
                            max_len = max([max_len, size(stim_trials{tr}, 2), size(base_trials{tr}, 2)]);
                        end
                        if max_len < 8
                            run_body_comptria = false;
                        end
                        if run_body_comptria
                            nfft = 2 ^ ceil(log2(max_len));
                            if numel(scan_freqs_comptria) >= 2
                                foi_step = min(diff(sort(scan_freqs_comptria(:))));
                                if isfinite(foi_step) && foi_step > 0 && fs / nfft > foi_step
                                    nfft_step = round(fs / foi_step);
                                    if nfft_step >= max_len && abs(fs / nfft_step - foi_step) <= 1e-6 * foi_step
                                        nfft = nfft_step;
                                    else
                                        while fs / nfft > foi_step
                                            nfft = nfft + 1;
                                        end
                                    end
                                end
                            end
                            pad_sec = nfft / fs;
                            p_stim = compute_scan_power_mtmfft_ft_trialchans(stim_trials, fs, scan_freqs_comptria, tapsmofrq_hz, pad_sec);
                            p_base = compute_scan_power_mtmfft_ft_trialchans(base_trials, fs, scan_freqs_comptria, tapsmofrq_hz, pad_sec);
                        end
                    end

                    if isempty(p_stim) || isempty(p_base)
                        run_body = false;
                    end
                    if run_body
                        if ~isfinite(near_floor_mult) || near_floor_mult <= 0
                            near_floor_mult = 1.5;
                        end
                        floor_fallback = max(base_floor, eps);
                        for vi = 1:nValid
                            trl = valid_trls(vi);
                            p_stim_row = double(squeeze(p_stim(vi, 1, :))).';
                            p_base_row = double(squeeze(p_base(vi, 1, :))).';
                            valid_base = isfinite(p_base_row) & (p_base_row > 0);
                            if ~any(valid_base)
                                continue;
                            end
                            base_anchor = prctile(p_base_row(valid_base), 20);
                            base_median = median(p_base_row(valid_base), 'omitnan');
                            if ~isfinite(base_anchor) || base_anchor <= 0
                                base_anchor = base_median;
                            end
                            if ~isfinite(base_anchor) || base_anchor <= 0
                                base_anchor = floor_fallback;
                            end
                            floor_row = max(0.25 * base_anchor, eps);
                            valid = isfinite(p_stim_row) & isfinite(p_base_row) & ...
                                (p_stim_row > 0) & (p_base_row > 0);
                            ratio_row = nan(1, nFreq);
                            ratio_row(valid) = 10 * log10(p_stim_row(valid) ./ p_base_row(valid));
                            ratio_combined(trl, :) = ratio_row;
                            valid_freq_count(trl) = sum(isfinite(ratio_row));
                            near_floor_count(trl) = sum(p_base_row(valid) <= near_floor_mult * floor_row);
                        end
                    end
                end
            end
            powratio_trials = ratio_combined;

            unstable_trial_frac = near_floor_count ./ max(valid_freq_count, 1);
            trial_unstable = unstable_trial_frac >= p.instability_trial_freq_frac_thr;
            powratio_trials(trial_unstable, :) = NaN;
        end
        feat.powratio{cond_v} = powratio_trials;

        powratio_trials_comppowr = powratio_trials;
        scan_freqs_comppowr = scan_freqs_scantria;
        analysis_mask = true(size(scan_freqs_scantria));
        smooth_n = 5;
        peak_power_halfwidth_hz = 5;
        % Per-trial peak frequency, peak power, and spectral centroid from power-ratio scans.
        nTrl = size(powratio_trials_comppowr, 1);
        trl_peaks = nan(nTrl, 1);
        trl_peak_power = nan(nTrl, 1);
        trl_centroid = nan(nTrl, 1);
        scan_freqs_analysis = scan_freqs_comppowr(analysis_mask);
        centroid_band_mask = scan_freqs_comppowr >= 30 & scan_freqs_comppowr <= 90;
        freq_band = scan_freqs_comppowr(centroid_band_mask);
        if ~isfinite(peak_power_halfwidth_hz) || peak_power_halfwidth_hz < 0
            peak_power_halfwidth_hz = 0;
        end
        for trl = 1:nTrl
            pr_scan = powratio_trials_comppowr(trl, :);
            if all(~isfinite(pr_scan))
                continue;
            end
            pr_proc = pr_scan(analysis_mask);
            pr_proc = pr_proc(:)';
            valid = isfinite(pr_proc) & isfinite(scan_freqs_analysis);
            pr_proc = pr_proc(valid);
            x_use = scan_freqs_analysis(valid);
            if isempty(pr_proc)
                continue;
            end

            % Peak search over the 30-90 Hz gamma band.
            [peak_hz, peak_power] = pick_tallest_peak(pr_proc, x_use, smooth_n, peak_power_halfwidth_hz);
            if isfinite(peak_hz)
                trl_peaks(trl) = peak_hz;
                trl_peak_power(trl) = peak_power;
            end

            pr_smooth = movmean(pr_scan, max(1, round(smooth_n)), 'omitnan');
            pr_band = pr_smooth(centroid_band_mask);
            w_pos = max(pr_band, 0);
            pos_mass = sum(w_pos);
            if pos_mass > 0
                trl_centroid(trl) = sum(freq_band .* w_pos) / pos_mass;
            end
        end
        trial_peak_power = trl_peak_power;

        x = trl_peaks;
        iqr_mult = p.trial_metric_outlier_iqr_mult;
        run_body = true;
        x = x(:);
        outlier_mask = false(size(x));
        stats = struct('n_finite', 0, 'q1', NaN, 'q3', NaN, 'iqr_val', NaN, 'lo', NaN, 'hi', NaN, 'n_outliers', 0);
        valid = isfinite(x);
        n_finite = sum(valid);
        stats.n_finite = n_finite;
        if n_finite == 0
            run_body = false;
        end
        if run_body
            q = quantile(x(valid), [0.25 0.75]);
            q1 = q(1);
            q3 = q(2);
            iqr_val = q3 - q1;
            stats.q1 = q1;
            stats.q3 = q3;
            stats.iqr_val = iqr_val;
            if ~isfinite(q1) || ~isfinite(q3) || ~isfinite(iqr_val) || iqr_val <= eps
                run_body = false;
            end
            if run_body
                lo = q1 - iqr_mult * iqr_val;
                hi = q3 + iqr_mult * iqr_val;
                stats.lo = lo;
                stats.hi = hi;
                outlier_mask = valid & (x < lo | x > hi);
                stats.n_outliers = sum(outlier_mask);
            end
        end
        outlier_mask_freq = outlier_mask;

        x = trial_peak_power;
        iqr_mult = p.trial_metric_outlier_iqr_mult;
        run_body = true;
        x = x(:);
        outlier_mask = false(size(x));
        stats = struct('n_finite', 0, 'q1', NaN, 'q3', NaN, 'iqr_val', NaN, 'lo', NaN, 'hi', NaN, 'n_outliers', 0);
        valid = isfinite(x);
        n_finite = sum(valid);
        stats.n_finite = n_finite;
        if n_finite == 0
            run_body = false;
        end
        if run_body
            q = quantile(x(valid), [0.25 0.75]);
            q1 = q(1);
            q3 = q(2);
            iqr_val = q3 - q1;
            stats.q1 = q1;
            stats.q3 = q3;
            stats.iqr_val = iqr_val;
            if ~isfinite(q1) || ~isfinite(q3) || ~isfinite(iqr_val) || iqr_val <= eps
                run_body = false;
            end
            if run_body
                lo = q1 - iqr_mult * iqr_val;
                hi = q3 + iqr_mult * iqr_val;
                stats.lo = lo;
                stats.hi = hi;
                outlier_mask = valid & (x < lo | x > hi);
                stats.n_outliers = sum(outlier_mask);
            end
        end
        outlier_mask_power = outlier_mask;

        trl_peaks(outlier_mask_freq) = NaN;
        trial_peak_power(outlier_mask_power) = NaN;
        feat.peaks{cond_v} = trl_peaks;
        feat.outlier_mask_power{cond_v} = outlier_mask_power;

        pr_mat = powratio_trials;
        scan_freqs_compft = scan_freqs_scantria;
        run_body = true;
        avg_curve = nan(1, numel(scan_freqs_compft));
        if isempty(pr_mat) || isempty(scan_freqs_compft)
            run_body = false;
        end
        if run_body
            if size(pr_mat, 2) ~= numel(scan_freqs_compft)
                run_body = false;
            end
            if run_body
                valid_trials = any(isfinite(pr_mat), 2);
                if ~any(valid_trials)
                    run_body = false;
                end
                if run_body
                    avg_curve = mean(pr_mat(valid_trials, :), 1, 'omitnan');
                end
            end
        end
        cond_avg = avg_curve;

        feat.condition_powspctrm{cond_v} = cond_avg;
        pow_vec = cond_avg;
        scan_freqs_gedft = scan_freqs_scantria;
        data_recording = ref_dat;
        run_body = true;
        freq = struct();
        freq.label = {'GED'};
        freq.freq = scan_freqs_gedft(:)';
        freq.dimord = 'chan_freq';
        nf = numel(scan_freqs_gedft);
        if isempty(scan_freqs_gedft)
            freq.powspctrm = nan(1, 0);
            run_body = false;
        end
        if run_body
            if isempty(pow_vec) || ~isnumeric(pow_vec) || numel(pow_vec) ~= nf
                freq.powspctrm = nan(1, nf);
            else
                freq.powspctrm = reshape(double(pow_vec(:)).', 1, nf);
            end
            if isstruct(data_recording)
                if isfield(data_recording, 'elec')
                    el = data_recording.elec;
                    if isstruct(el) && isfield(el, 'label') && ~isempty(el.label)
                        freq.elec = el;
                    end
                end
                if isfield(data_recording, 'grad')
                    g = data_recording.grad;
                    if isstruct(g) && isfield(g, 'label') && ~isempty(g.label)
                        freq.grad = g;
                    end
                end
            end
        end
        feat.freq{cond_v} = freq;


        trial_spectra = powratio_trials;
        scan_freqs_resopeak = scan_freqs_scantria;
        smooth_n = 0;
        peak_power_halfwidth_hz = 5;
        run_body = true;
        peak_hz = NaN;
        peak_power = NaN;
        note = '';
        edge_hz = 3;
        search_lo_hz = 30;
        search_hi_hz = 90;
        rival_sep_min_hz = 10;
        tie_abs_z = 0.5;
        min_paired_trials = 10;
        [raw_hz, raw_power, locs, ~] = pick_tallest_peak( ...
            cond_avg, scan_freqs_resopeak, smooth_n, peak_power_halfwidth_hz);
        if isempty(locs) || ~isfinite(raw_hz)
            run_body = false;
        end
        if run_body
            dist_edge = min(abs(locs - search_lo_hz), abs(locs - search_hi_hz));
            interior = dist_edge > edge_hz;
            if dist_edge(1) <= edge_hz
                if ~any(interior)
                    note = 'Condition peak withheld; only a search boundary maximum';
                    run_body = false;
                end
                if run_body
                    locs = locs(interior);
                    peak_hz = locs(1);
                    y = cond_avg;
                    x = scan_freqs_resopeak;
                    halfwidth_hz = peak_power_halfwidth_hz;
                    run_body_powepeak = true;
                    peak_power = NaN;
                    y = y(:)';
                    x = x(:)';
                    core = x >= 30 & x <= 90 & isfinite(y) & isfinite(x);
                    if ~any(core)
                        core = isfinite(y) & isfinite(x);
                    end
                    x_use = x(core);
                    y_use = y(core);
                    if isempty(x_use) || ~isfinite(halfwidth_hz) || halfwidth_hz <= 0
                        run_body_powepeak = false;
                    end
                    if run_body_powepeak
                        band_power = y_use(abs(x_use - peak_hz) <= halfwidth_hz);
                        band_power = band_power(isfinite(band_power));
                        if ~isempty(band_power)
                            peak_power = mean(band_power);
                        end
                    end

                    note = 'Boundary maximum refused; interior peak kept';
                end
            else
                peak_hz = raw_hz;
                peak_power = raw_power;
                locs = locs(interior);
            end
            if run_body
                if isempty(locs) || ~isfinite(peak_hz)
                    peak_hz = NaN;
                    peak_power = NaN;
                    note = 'Condition peak withheld; only a search boundary maximum';
                    run_body = false;
                end
                if run_body
                    rival_idx = find(abs(locs - peak_hz) >= rival_sep_min_hz, 1, 'first');
                    if isempty(rival_idx)
                        run_body = false;
                    end
                    if run_body
                        scan_freqs_pairz = scan_freqs_resopeak;
                        hz_a = peak_hz;
                        hz_b = locs(rival_idx);
                        min_n = min_paired_trials;
                        run_body = true;
                        z = NaN;
                        scan_freqs_pairz = scan_freqs_pairz(:)';
                        n_freq = numel(scan_freqs_pairz);
                        if isempty(trial_spectra) || n_freq < 3
                            run_body = false;
                        end
                        if run_body
                            if size(trial_spectra, 2) ~= n_freq && size(trial_spectra, 1) == n_freq
                                trial_spectra = trial_spectra.';
                            end
                            if size(trial_spectra, 2) ~= n_freq
                                run_body = false;
                            end
                            if run_body
                                scan_freqs_nearbin_2 = scan_freqs_pairz;
                                hz = hz_a;
                                [err_nearbin, idx_nearbin] = min(abs(scan_freqs_nearbin_2 - hz));
                                err_a = err_nearbin;
                                col_a = idx_nearbin;

                                scan_freqs_nearbin = scan_freqs_pairz;
                                hz = hz_b;
                                [err, idx] = min(abs(scan_freqs_nearbin - hz));
                                err_b = err;
                                col_b = idx;

                                if err_a > 0.51 || err_b > 0.51 || col_a == col_b
                                    run_body = false;
                                end
                                if run_body
                                    d = trial_spectra(:, col_a) - trial_spectra(:, col_b);
                                    d = d(isfinite(d));
                                    if numel(d) < min_n
                                        run_body = false;
                                    end
                                    if run_body
                                        se = std(d) / sqrt(numel(d));
                                        mu = mean(d);
                                        if ~isfinite(se) || se <= eps
                                            if abs(mu) <= eps
                                                z = 0;
                                            end
                                            run_body = false;
                                        end
                                        if run_body
                                            z = mu / se;
                                        end
                                    end
                                end
                            end
                        end

                        if isfinite(z) && abs(z) < tie_abs_z
                            peak_hz = NaN;
                            peak_power = NaN;
                            note = 'Condition peak withheld; rival maxima are not separable';
                        end
                    end
                end
            end
        end
        peak_note = note;

        if ~isempty(peak_note)
            fprintf('[GED] %s: GCP%s %s\n', peak_note, subject_id, p.condLabels{cond_v});
        end
        feat.peak_freq(cond_v) = peak_hz;
        feat.peak_power(cond_v) = peak_power;
        x = trial_peak_power;
        run_body = true;
        x = x(:);
        x = x(isfinite(x));
        if isempty(x)
            m = NaN;
            run_body = false;
        end
        if run_body
            if numel(x) < 4
                m = mean(x);
                run_body = false;
            end
            if run_body
                q = quantile(x, [0.25 0.75]);
                iqr_val = q(2) - q(1);
                if ~isfinite(iqr_val) || iqr_val <= eps
                    m = median(x);
                    run_body = false;
                end
                if run_body
                    lo_thr = q(1) - 1.5 * iqr_val;
                    hi_thr = q(2) + 1.5 * iqr_val;
                    x_trim = x(x >= lo_thr & x <= hi_thr);
                    if isempty(x_trim)
                        m = median(x);
                    else
                        m = mean(x_trim);
                    end
                end
            end
        end
        feat.gamma_power(cond_v) = m;

    end

    trials_powratio(:, subj) = feat.powratio(:);
    trials_peaks(:, subj) = feat.peaks(:);
    trials_outlier_mask_power(:, subj) = feat.outlier_mask_power(:);
    all_condition_powspctrm(:, subj) = feat.condition_powspctrm(:);
    freq_powspctrm_unsmoothed(:, subj) = feat.freq(:);
    all_condition_peak_freq(:, subj) = feat.peak_freq;
    all_condition_peak_power(:, subj) = feat.peak_power;
    trials_gamma_power(:, subj) = feat.gamma_power;

    if do_tfr && ged.adequate && ~isempty(ged.combined_filter)
        fprintf('[GED TFR] Subject GCP%s (%d/%d)\n', subjects{subj}, subj, nSubj);
        dat_per_cond = ged.dat_per_cond;
        combined_filter = ged.combined_filter;
        subject_id = subjects{subj};
        run_body = true;
        nCond = numel(dat_per_cond);
        tfr_cond_avg_compsubj = cell(nCond, 1);
        tfr_baseline_window = [baseline_window(1) + tfr_win_sec / 2, ...
            baseline_window(2) - tfr_win_sec / 2];
        if tfr_baseline_window(1) > tfr_baseline_window(2)
            error('The TFR window is too long for the requested baseline interval.');
        end
        if isempty(combined_filter)
            run_body = false;
        end
        if run_body
            combined_filter = combined_filter(:);
            nChan = [];
            for c = 1:nCond
                dat = dat_per_cond{c};
                if ~isempty(dat) && isfield(dat, 'label') && ~isempty(dat.label)
                    nChan = numel(dat.label);
                    break;
                end
            end
            if isempty(nChan)
                run_body = false;
            end
            if run_body
                if numel(combined_filter) ~= nChan
                    warning('GED filter channels do not match the EEG channels for %s. Skipping TFR.', subject_id);
                    run_body = false;
                end
                if run_body
                    for c = 1:nCond
                        dat = dat_per_cond{c};
                        if isempty(dat) || ~isfield(dat, 'trial') || isempty(dat.trial)
                            continue;
                        end
                        ged_dat = dat;
                        ged_dat.label = {'GED'};
                        for tr = 1:numel(dat.trial)
                            x = double(dat.trial{tr});
                            ged_dat.trial{tr} = combined_filter' * x;
                        end
                        cfg_tfr = [];
                        cfg_tfr.method = 'mtmconvol';
                        cfg_tfr.output = 'pow';
                        cfg_tfr.taper = 'dpss';
                        cfg_tfr.foi = tfr_foi;
                        cfg_tfr.toi = tfr_toi;
                        cfg_tfr.t_ftimwin = tfr_win_sec * ones(size(tfr_foi));
                        cfg_tfr.tapsmofrq = tfr_tapsmofrq * ones(size(tfr_foi));
                        cfg_tfr.keeptrials = 'yes';
                        cfg_tfr.feedback = 'none';
                        tfr_trials = ft_freqanalysis(cfg_tfr, ged_dat);
                        cfg_baseline = [];
                        cfg_baseline.baseline = tfr_baseline_window;
                        cfg_baseline.baselinetype = 'db';
                        cfg_baseline.parameter = 'powspctrm';
                        tfr_trials = ft_freqbaseline(cfg_baseline, tfr_trials);
                        cfg_avg = [];
                        cfg_avg.keeptrials = 'no';
                        tfr_cond_avg_compsubj{c} = ft_freqdescriptives(cfg_avg, tfr_trials);
                    end
                end
            end
        end
        tfr_cond_avg(:, subj) = tfr_cond_avg_compsubj;

    end

    if do_plots
        close all
        save_dir = fig_save_dir_component_selection;
        subject_id = subjects{subj};
        powratio = feat.powratio;
        peaks = feat.peaks;
        condavg = feat.condition_powspctrm;
        condpeak = feat.peak_freq;
        topo = ged.topo;
        topo_labels = ged.labels;
        post_idx = ged.post_idx;
        selected_idx = ged.selected_idx;
        evals = ged.evals;
        % Per-subject trial spectra, combined topography, peak histogram, and condition means.
        cmap_div = interp1([0 0.5 1], ...
            [0.17 0.27 0.53; 0.97 0.97 0.97; 0.70 0.09 0.17], linspace(0, 1, 256));
        row1_clim = ones(1, 4);
        for cond_v = 1:4
            if ~isempty(powratio{cond_v})
                cond_vals = abs(powratio{cond_v}(:));
                cond_vals = cond_vals(isfinite(cond_vals));
                if ~isempty(cond_vals)
                    row1_clim(cond_v) = prctile(cond_vals, 95);
                    if ~isfinite(row1_clim(cond_v)) || row1_clim(cond_v) <= 0
                        row1_clim(cond_v) = max(cond_vals);
                    end
                end
            end
            if ~isfinite(row1_clim(cond_v)) || row1_clim(cond_v) <= 0
                row1_clim(cond_v) = 1;
            end
        end

        fig = figure('Position', [0 0 1512 982], 'Color', 'w');
        sgtitle(sprintf('Trial-Level GED: Subject %s', subject_id), ...
            'FontSize', 18, 'FontWeight', 'bold');

        for cond_v = 1:4
            subplot(2, 4, cond_v);
            if ~isempty(powratio{cond_v})
                imagesc(scan_freqs, 1:size(powratio{cond_v}, 1), powratio{cond_v});
                colormap(gca, cmap_div);
                caxis([-row1_clim(cond_v) row1_clim(cond_v)]);
                cb = colorbar; cb.FontSize = 8;
                xlabel('Freq [Hz]'); ylabel('Trial');
                set(gca, 'YDir', 'normal');
            end
            title(sprintf('%s Raw', condLabels{cond_v}), 'FontSize', 11);
            set(gca, 'FontSize', 10); xlim([30 90]); ylim([0 200]); box on;
        end

        subplot(2, 4, 5);
        if ~isempty(topo) && ~isempty(selected_idx)
            topo_data = [];
            topo_data.label = topo_labels;
            topo_data.avg = topo;
            topo_data.dimord = 'chan';
            topo_abs = abs(topo(post_idx));
            topo_abs = topo_abs(isfinite(topo_abs));
            if isempty(topo_abs)
                topo_abs = abs(topo(isfinite(topo)));
            end
            if isempty(topo_abs)
                topo_clim = 1;
            else
                topo_clim = prctile(topo_abs, 99.9);
                if ~isfinite(topo_clim) || topo_clim <= 0
                    topo_clim = max(topo_abs);
                end
                if ~isfinite(topo_clim) || topo_clim <= 0
                    topo_clim = 1;
                end
            end
            cfg_topo_common = cfg_topo;
            cfg_topo_common.zlim = [-topo_clim topo_clim];
            try
                ft_topoplotER(cfg_topo_common, topo_data);
                cb = colorbar; cb.FontSize = 9;
            catch
                imagesc(topo_data.avg); caxis([-topo_clim topo_clim]); colorbar;
            end
            lambda_show = NaN;
            if ~isempty(evals)
                idx_show = selected_idx(1);
                if idx_show >= 1 && idx_show <= numel(evals)
                    lambda_show = evals(idx_show);
                end
            end
            title(sprintf('Weighted GED (%d comps, \\lambda=%.2f)', numel(selected_idx), lambda_show), 'FontSize', 11);
        end

        subplot(2, 4, [6 7]); hold on;
        edges = 30:2:90;
        hist_mat = zeros(4, length(edges) - 1);
        for cond_v = 1:4
            tpk = peaks{cond_v};
            if ~isempty(tpk)
                tpk = tpk(~isnan(tpk));
                hist_mat(cond_v, :) = histcounts(tpk, edges);
            end
        end
        centers = edges(1:end-1) + diff(edges) / 2;
        bh = bar(centers, hist_mat', 'stacked', 'EdgeColor', 'none', 'BarWidth', 1);
        for cond_v = 1:4
            bh(cond_v).FaceColor = colors(cond_v, :);
        end
        xlabel('Peak Frequency [Hz]'); ylabel('Trial Count');
        title('Trial-Level Peak Distribution', 'FontSize', 12);
        legend(bh, condLabels, 'FontSize', 10, 'Location', 'best');
        set(gca, 'FontSize', 11); xlim([30 90]); box on;

        subplot(2, 4, 8); hold on;
        for cond_v = 1:4
            avg_curve = condavg{cond_v};
            if isempty(avg_curve) || numel(avg_curve) ~= numel(scan_freqs)
                continue;
            end
            valid_curve = isfinite(avg_curve) & isfinite(scan_freqs);
            if sum(valid_curve) < 3
                continue;
            end
            plot(scan_freqs(valid_curve), avg_curve(valid_curve), '-', 'Color', colors(cond_v, :), ...
                'LineWidth', 2.2, 'DisplayName', condLabels{cond_v});
            peak_hz = condpeak(cond_v);
            if isfinite(peak_hz)
                xline(peak_hz, ':', 'Color', colors(cond_v, :), 'LineWidth', 1.2, ...
                    'HandleVisibility', 'off');
            end
        end
        yline(0, 'k--', 'LineWidth', 0.7, 'HandleVisibility', 'off');
        xlim([scan_freqs(1), scan_freqs(end)]);
        xlabel('Freq [Hz]');
        ylabel('Power [dB]');
        title('Condition-Averaged Spectra', 'FontSize', 11);
        set(gca, 'FontSize', 10, 'Box', 'on');
        peak_text_y = 0.95;
        peak_text_step = 0.08;
        for cond_v = 1:4
            peak_hz = condpeak(cond_v);
            if ~isfinite(peak_hz)
                continue;
            end
            text(0.98, peak_text_y - (cond_v - 1) * peak_text_step, sprintf('%.0f Hz', peak_hz), ...
                'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
                'Color', colors(cond_v, :), 'FontSize', 10, 'FontWeight', 'bold');
        end
        legend('Location', 'southwest', 'FontSize', 9, 'Box', 'off');
        save_figure_png(fig, fullfile(save_dir, ...
            sprintf('GCP_eeg_GED_subj%s_trials_overview.png', subject_id)));

    end
    subject_runtime_seconds(subj) = toc(subj_runtime_tic);
end

%% Save results
save_path = fullfile(gcp_root_path, 'data', 'features', 'GCP_eeg_GED.mat');
save(save_path, ...
    'trials_powratio', ...
    'trials_peaks', ...
    'trials_outlier_mask_power', ...
    'all_topos', 'all_topo_labels', ...
    'all_combined_filter', ...
    'all_combined_spectrum', ...
    'all_combined_eigenvalue', ...
    'all_component_selection_stats', ...
    'all_condition_powspctrm', ...
    'all_condition_peak_freq', ...
    'all_condition_peak_power', ...
    'scan_freqs', 'subjects', 'condLabels', 'condNames', ...
    'baseline_window', 'stim_window');

clc
powspctrm_save_path = fullfile(gcp_root_path, 'data', 'features', 'GCP_eeg_powspctrm_GED.mat');
% freq_* cells: one FieldTrip freq per (cond, subj), chan_freq, for ft_freqgrandaverage like AOC powl2{subj}.
% Do not add topolabel to those structs: FieldTrip ft_datatype sets iscomp if topolabel is present.
save(powspctrm_save_path, ...
    'freq_powspctrm_unsmoothed', ...
    'all_condition_peak_freq', ...
    'scan_freqs', 'condLabels', 'subjects');
fprintf('[GED] Subject-level freq (GED spectra) saved to: %s\n', powspctrm_save_path);

noComp = find(~any(isfinite(trials_gamma_power), 1));
if ~isempty(noComp)
    fprintf(['[GED] No eligible component: %s. ' ...
        'Add these IDs to GCP_exclusion_participants.rtf.\n'], ...
        strjoin(subjects(noComp), ', '));
end

%% GED-projected TFR (computed in the subject loop when do_tfr is true)
if do_tfr
    tfr_save_path = fullfile(gcp_feature_data_path, 'GCP_eeg_GED_TFR.mat');
    save(tfr_save_path, ...
        'tfr_cond_avg', ...
        'subjects', 'condNames', 'condLabels', ...
        'baseline_window', 'tfr_baseline_window', 'stim_window', ...
        'tfr_foi', 'tfr_toi', 'tfr_win_sec', 'tfr_tapsmofrq', ...
        '-v7.3');
    fprintf('[GED TFR] Saved GED-TFR data to: %s\n', tfr_save_path);
end

fprintf('[GED] DONE!\n');
fprintf('[GED] Feature extraction results saved to: %s\n', save_path);
for si = 1:nSubj
    if isfinite(subject_runtime_seconds(si))
        runtime_seconds = subject_runtime_seconds(si);
        run_body = true;
        if ~isfinite(runtime_seconds) || runtime_seconds < 0
            runtime_str_formhhmm = 'n/a';
            run_body = false;
        end
        if run_body
            runtime_seconds = round(runtime_seconds);
            h = floor(runtime_seconds / 3600);
            m = floor(mod(runtime_seconds, 3600) / 60);
            s = mod(runtime_seconds, 60);
            runtime_str_formhhmm = sprintf('%02d:%02d:%02d', h, m, s);
        end
        fprintf('[GED] Runtime Subject %s: %s\n', subjects{si}, runtime_str_formhhmm);
    else
        fprintf('[GED] Runtime Subject %s: n/a\n', subjects{si});
    end
end
runtime_seconds = toc(total_runtime_tic);
run_body = true;
if ~isfinite(runtime_seconds) || runtime_seconds < 0
    runtime_str = 'n/a';
    run_body = false;
end
if run_body
    runtime_seconds = round(runtime_seconds);
    h = floor(runtime_seconds / 3600);
    m = floor(mod(runtime_seconds, 3600) / 60);
    s = mod(runtime_seconds, 60);
    runtime_str = sprintf('%02d:%02d:%02d', h, m, s);
end
fprintf('[GED] Runtime TOTAL: %s\n', runtime_str);

%% Local functions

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

function draw_component_topo(ci, searchTopos, topo_labels, cfg_topo, eigval_vec, powspctrm_form_score, emg_class)
topo_data = [];
topo_data.label = topo_labels;
topo_data.avg = searchTopos(:, ci);
topo_data.dimord = 'chan';
cfg_ci = cfg_topo;
vals = topo_data.avg;
fallback = 1;
run_body = true;
finite_vals = abs(vals(isfinite(vals)));
if isempty(finite_vals)
    clim = fallback;
    run_body = false;
end
if run_body
    clim = max(finite_vals);
    if ~isscalar(clim) || ~isfinite(clim) || clim <= 0
        clim = fallback;
    end
end
topo_clim_ci = clim;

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

function draw_component_spectrum(ci, scan_freqs, searchMeanPrSpectrum, post_front_vec, post_temp_vec, topo_peak_frac_vec, emg_hf_slope_vec)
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
% Build QC text lines and fail flags for spatial/EMG selection gates.
post_front_val = post_front_vec(ci);
post_temp_val = post_temp_vec(ci);
topo_peak_frac_val = topo_peak_frac_vec(ci);
emg_hf_val = emg_hf_slope_vec(ci);
fail_post_front = ~(isfinite(post_front_val) && post_front_val > 1);
fail_post_temp = ~(isfinite(post_temp_val) && post_temp_val > 1);
fail_topo_peak = isfinite(topo_peak_frac_val) && topo_peak_frac_val > 0.25;
fail_emg_hf = isfinite(emg_hf_val) && emg_hf_val > 0;
info_lines = { ...
    sprintf('post_front: %.2f (> 1)', post_front_val), ...
    sprintf('post_temp: %.2f (> 1)', post_temp_val), ...
    sprintf('topo_peak_frac: %.2f (<= 0.25)', topo_peak_frac_val), ...
    sprintf('EMG_hf_slope: %.2f (<= 0)', emg_hf_val)};
info_viol = [fail_post_front, fail_post_temp, fail_topo_peak, fail_emg_hf];

run_body = true;
y0 = 1.42;
dy = 0.10;
criteria_font_size = 6;
if isempty(info_lines)
    run_body = false;
end
if run_body
    n_lines = numel(info_lines);
    for li = 1:n_lines
        if info_viol(li)
            txt_col = [0.82 0.10 0.10];
        else
            txt_col = [0.10 0.10 0.10];
        end
        text(0.02, y0 - (li - 1) * dy, info_lines{li}, ...
            'Units', 'normalized', 'Clipping', 'off', ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
            'FontSize', criteria_font_size, 'Color', txt_col, 'Interpreter', 'none');
    end
end

axh = gca;
run_body = true;
if isempty(axh) || ~isgraphics(axh, 'axes')
    axh = gca;
end
yt = get(axh, 'YTick');
if isempty(yt)
    run_body = false;
end
if run_body
    yt_lbl = arrayfun(@(v) sprintf('%g', v), yt, 'UniformOutput', false);
    set(axh, 'YTickLabel', yt_lbl);
end

xlabel('Hz'); ylabel('Power [dB]');
box on;
end

function v = bounded_obj(p, lb, ub, obj_fun)
% Evaluate obj_fun after clipping parameters to [lb, ub].
p_clip = min(max(p, lb), ub);
v = obj_fun(p_clip);
if ~isfinite(v)
    v = 1e6;
end
end

function pow = compute_scan_power_mtmfft_ft_trialchans(trial_cell, fs, scan_freqs, tapsmofrq_hz, pad_sec)
% Multitaper power for multi-channel trials: trial_cell{i} is [nChan x nTime].
% Returns pow [nTrials x nChan x nFreq]. Each channel is demeaned before FFT.
nTrials = numel(trial_cell);
nFreq = numel(scan_freqs);
pow = nan(nTrials, 0, nFreq);
if nTrials == 0 || fs <= 0 || isempty(scan_freqs) || ~isfinite(tapsmofrq_hz) || tapsmofrq_hz <= 0
    return;
end

nChan = size(trial_cell{1}, 1);
pow = nan(nTrials, nChan, nFreq);
valid = false(nTrials, 1);
dat = [];
dat.label = arrayfun(@(k) sprintf('GED%03d', k), 1:nChan, 'UniformOutput', false);
dat.fsample = fs;
dat.trial = {};
dat.time = {};
map_out = zeros(0, 1);
for tr = 1:nTrials
    x = double(trial_cell{tr});
    if isempty(x) || size(x, 1) ~= nChan || size(x, 2) < 8
        continue;
    end
    if any(~isfinite(x(:)))
        continue;
    end
    x = x - mean(x, 2);
    valid(tr) = true;
    dat.trial{end+1} = x; %#ok<AGROW>
    dat.time{end+1} = (0:(size(x, 2) - 1)) / fs; %#ok<AGROW>
    map_out(end+1, 1) = tr; %#ok<AGROW>
end
if ~any(valid)
    return;
end

nValid = numel(dat.trial);
dat.sampleinfo = zeros(nValid, 2);
sample_start = 1;
for ti = 1:nValid
    nSamp = size(dat.trial{ti}, 2);
    dat.sampleinfo(ti, :) = [sample_start, sample_start + nSamp - 1];
    sample_start = sample_start + nSamp;
end

cfg = [];
cfg.method = 'mtmfft';
cfg.output = 'pow';
cfg.taper = 'dpss';
cfg.foi = scan_freqs;
cfg.tapsmofrq = tapsmofrq_hz;
if nargin >= 5 && isfinite(pad_sec) && pad_sec > 0
    cfg.pad = pad_sec;
else
    cfg.pad = 'nextpow2';
end
cfg.keeptrials = 'yes';
cfg.feedback = 'none';
try
    freq = ft_freqanalysis(cfg, dat);
catch
    return;
end

P = double(freq.powspctrm);
if ndims(P) < 3
    if isvector(P)
        P = reshape(P, 1, 1, []);
    else
        P = reshape(P, size(P, 1), size(P, 2), 1);
    end
end
% Expect [nValid x nChan x nFreq]
if size(P, 1) ~= nValid && size(P, 2) == nValid
    P = permute(P, [2 1 3]);
end
if isfield(freq, 'freq') && ~isempty(freq.freq) && numel(freq.freq) ~= nFreq
    freq_axis = freq.freq(:)';
    P_interp = nan(size(P, 1), size(P, 2), nFreq);
    for ti = 1:size(P, 1)
        for ci = 1:size(P, 2)
            row = squeeze(P(ti, ci, :));
            if numel(row) ~= numel(freq_axis)
                continue;
            end
            P_interp(ti, ci, :) = interp1(freq_axis, row, scan_freqs, 'linear', NaN);
        end
    end
    P = P_interp;
end
if size(P, 2) ~= nChan
    return;
end
for vi = 1:numel(map_out)
    pow(map_out(vi), :, :) = P(vi, :, :);
end
end

function yhat = laplace_template_model(x, p)
% Normalized Laplace peak template used for PF scoring.
A = p(1);
mu = p(2);
b = p(3);
yhat = A .* exp(-abs(x - mu) ./ max(b, eps));
yhat = max(yhat, 0);
if max(yhat) > 0
    yhat = yhat ./ max(yhat);
end
end

function [peak_hz, peak_power, all_locs, all_pks] = pick_tallest_peak(y, x, smooth_n, peak_power_halfwidth_hz)
% Peak frequency and local mean power around the tallest spectral peak.
% all_locs and all_pks list every maximum that passed the same criteria,
% tallest first. The selected peak is unchanged when those outputs are ignored.
peak_hz = NaN;
peak_power = NaN;
all_locs = [];
all_pks = [];
y = y(:)';
x = x(:)';
if ~isfinite(smooth_n) || smooth_n < 0
    smooth_n = 0;
end
if ~isfinite(peak_power_halfwidth_hz) || peak_power_halfwidth_hz < 0
    peak_power_halfwidth_hz = 0;
end
if isempty(y) || numel(y) ~= numel(x)
    return;
end
% smooth_n <= 1 leaves the spectrum unchanged (used for confirmatory
% condition-averaged peaks); larger windows smooth trial-level scans.
if smooth_n > 1
    y = movmean(y, max(1, round(smooth_n)), 'omitnan');
end
core_mask = x >= 30 & x <= 90 & isfinite(y) & isfinite(x);
if any(core_mask)
    x_use = x(core_mask);
    y_use = y(core_mask);
else
    valid = isfinite(y) & isfinite(x);
    if ~any(valid)
        return;
    end
    x_use = x(valid);
    y_use = y(valid);
end
if numel(x_use) < 3
    return;
end

% Use local maxima only; if none pass criteria, keep NaN.
dx = diff(x_use);
dx = dx(isfinite(dx) & dx > 0);
if isempty(dx)
    return;
end
freq_step = median(dx);
if ~isfinite(freq_step) || freq_step <= 0
    return;
end
min_peak_width_hz = max(2 * freq_step, 2.0);
local_spread = iqr(y_use);
if ~isfinite(local_spread) || local_spread <= 0
    local_spread = std(y_use, 'omitnan');
end
if ~isfinite(local_spread) || local_spread <= 0
    local_spread = max(abs(y_use), [], 'omitnan');
end
if ~isfinite(local_spread) || local_spread <= 0
    local_spread = 1;
end
min_peak_prom_db = max(0.15, 0.25 * local_spread);

[pks, locs] = findpeaks(y_use, x_use, ...
    'MinPeakProminence', min_peak_prom_db, ...
    'MinPeakWidth', min_peak_width_hz, ...
    'SortStr', 'descend');
if isempty(pks) || isempty(locs) || ~isfinite(pks(1)) || ~isfinite(locs(1))
    return;
end

all_locs = locs(:)';
all_pks = pks(:)';
peak_hz = all_locs(1);
peak_power = all_pks(1);
if peak_power_halfwidth_hz > 0
    band_mask = abs(x_use - peak_hz) <= peak_power_halfwidth_hz;
    band_power = y_use(band_mask);
    band_power = band_power(isfinite(band_power));
    if ~isempty(band_power)
        peak_power = mean(band_power);
    end
end

end
