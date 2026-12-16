%% GED eligibility with and without the Laplace peak-form gate
% Same 30 to 90 Hz covariance and the same other gates as GCP_eeg_fex_GED.m.
% Does not overwrite GCP_eeg_GED.mat.

startup
[subjects, paths, colors, headmodel] = setup('GCP'); %#ok<ASGLU>
global ft_default
ft_default.showcallinfo = 'no';

out_dir = '/Volumes/g_psyplafor_methlab$/Students/Arne/GCP/figures/controls';
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
set(0, 'DefaultFigureVisible', 'off');

baseline_window = [-1.5, -0.5];
stim_window = [0, 2.0];
band = [30 90];
scan_freqs = 30:1:90;
lambda = 0.05;
min_eigval = 1.1;
min_pf = 0.80;
condCodes = [61 62 63 64];
condNames = {'c25', 'c50', 'c75', 'c100'};

nSubj = numel(subjects);
nSearch = 10;
nFreq = numel(scan_freqs);
elig_pf = false(nSubj, nSearch);
elig_nopf = false(nSubj, nSearch);
only_pf = false(nSubj, nSearch);
lam = nan(nSubj, nSearch);
pf = nan(nSubj, nSearch);
post_front = nan(nSubj, nSearch);
post_temp = nan(nSubj, nSearch);
topo_frac = nan(nSubj, nSearch);
hf = nan(nSubj, nSearch);
spec = nan(nSubj, nSearch, nFreq);
spec_pf = nan(nSubj, nFreq);
spec_nopf = nan(nSubj, nFreq);
peak_pf = nan(nSubj, 1);
peak_nopf = nan(nSubj, 1);
ex50_pf = nan(nSubj, 1);
ex50_nopf = nan(nSubj, 1);
n_pf = nan(nSubj, 1);
n_nopf = nan(nSubj, 1);

for s = 1:nSubj
    t_subj = tic;
    fprintf('[NO PF] Loading %s\n', subjects{s});
    eeg = load(fullfile(paths.features, subjects{s}, 'eeg', 'dataEEG.mat'), ...
        'dataEEG_c25', 'dataEEG_c50', 'dataEEG_c75', 'dataEEG_c100');
    dataStructs = {eeg.dataEEG_c25, eeg.dataEEG_c50, eeg.dataEEG_c75, eeg.dataEEG_c100};
    clear eeg
    dat_per_cond = cell(1, 4);
    for c = 1:4
        dat = dataStructs{c};
        if isempty(dat) || ~isfield(dat, 'trialinfo')
            continue
        end
        trlIdx = find(dat.trialinfo == condCodes(c));
        if isempty(trlIdx)
            continue
        end
        dat_per_cond{c} = select_trials_by_index(dat, trlIdx);
    end
    clear dataStructs
    out = ged_gates(dat_per_cond, band, baseline_window, stim_window, ...
        lambda, headmodel, scan_freqs, min_eigval, min_pf);
    nHere = size(out.elig_pf, 1);
    elig_pf(s, 1:nHere) = out.elig_pf';
    elig_nopf(s, 1:nHere) = out.elig_nopf';
    only_pf(s, 1:nHere) = out.only_pf';
    lam(s, 1:nHere) = out.lambda';
    pf(s, 1:nHere) = out.pf';
    post_front(s, 1:nHere) = out.post_front';
    post_temp(s, 1:nHere) = out.post_temp';
    topo_frac(s, 1:nHere) = out.topo_frac';
    hf(s, 1:nHere) = out.hf';
    spec(s, 1:nHere, :) = out.spectra;
    spec_pf(s, :) = out.spec_pf;
    spec_nopf(s, :) = out.spec_nopf;
    peak_pf(s) = out.peak_pf;
    peak_nopf(s) = out.peak_nopf;
    ex50_pf(s) = out.ex50_pf;
    ex50_nopf(s) = out.ex50_nopf;
    n_pf(s) = out.n_pf;
    n_nopf(s) = out.n_nopf;
    clear dat_per_cond
    fprintf('[NO PF] %s  with PF %d, without PF %d, added by dropping PF %d, %.1f min\n', ...
        subjects{s}, out.n_pf, out.n_nopf, sum(out.only_pf), toc(t_subj) / 60);
    added = find(out.only_pf);
    for k = 1:numel(added)
        ci = added(k);
        fprintf('  C%d  lambda %.2f  PF %.2f  post/front %.2f  post/temp %.2f  topo %.2f  HF %.2f\n', ...
            ci, out.lambda(ci), out.pf(ci), out.post_front(ci), out.post_temp(ci), ...
            out.topo_frac(ci), out.hf(ci));
    end
end

fprintf('\n[NO PF] Median eligible with PF %.1f, without %.1f\n', ...
    median(n_pf, 'omitnan'), median(n_nopf, 'omitnan'));
fprintf('[NO PF] Median |peak shift| %.2f Hz\n', median(abs(peak_nopf - peak_pf), 'omitnan'));
fprintf('[NO PF] Median 50 Hz excess with PF %.2f dB, without %.2f dB\n', ...
    median(ex50_pf, 'omitnan'), median(ex50_nopf, 'omitnan'));

fig = figure('Position', [0 0 1512 982], 'Color', 'w');
for s = 1:nSubj
    subplot(2, 5, s); hold on;
    plot(scan_freqs, spec_pf(s, :), 'Color', [0.15 0.15 0.15], 'LineWidth', 1.8);
    plot(scan_freqs, spec_nopf(s, :), 'Color', [0.85 0.35 0.1], 'LineWidth', 1.6);
    xline(50, ':', 'Color', [0.6 0.6 0.6]);
    xlim([30 90]);
    title(sprintf('%s  %d to %d', subjects{s}, n_pf(s), n_nopf(s)));
    box off;
    if s == 1
        ylabel('Stim / base [dB]');
        legend({'With PF', 'Without PF'}, 'Box', 'off', 'Location', 'northeast');
    end
    if s > 5
        xlabel('Frequency [Hz]');
    end
end
print(fig, fullfile(out_dir, 'GCP_control_ged_no_pf.png'), '-dpng', '-r300');
close(fig);

save(fullfile(out_dir, 'GCP_control_ged_no_pf.mat'), ...
    'subjects', 'elig_pf', 'elig_nopf', 'only_pf', 'lam', 'pf', ...
    'post_front', 'post_temp', 'topo_frac', 'hf', 'spec', ...
    'spec_pf', 'spec_nopf', 'peak_pf', 'peak_nopf', 'ex50_pf', 'ex50_nopf', ...
    'n_pf', 'n_nopf', 'scan_freqs', '-v7.3');
fprintf('[NO PF] Saved %s\n', out_dir);

function out = ged_gates(dat_per_cond, band, baseline_window, stim_window, ...
    lambda, headmodel, scan_freqs, min_eigval, min_pf)
out = struct();
ref = [];
for c = 1:numel(dat_per_cond)
    if ~isempty(dat_per_cond{c})
        ref = dat_per_cond{c};
        break
    end
end
labels = ref.label;
nChans = numel(labels);
fs = ref.fsample;
cfg_filt = [];
cfg_filt.bpfilter = 'yes';
cfg_filt.bpfreq = band;
cfg_filt.bpfilttype = 'fir';
cfg_filt.bpfiltord = round(3 * fs / band(1));
cfg_filt.feedback = 'none';
covStim = zeros(nChans);
covBase = zeros(nChans);
nTot = 0;
for c = 1:numel(dat_per_cond)
    dat = dat_per_cond{c};
    if isempty(dat) || ~isfield(dat, 'trial') || isempty(dat.trial)
        continue
    end
    dat_f = ft_preprocessing(cfg_filt, dat);
    nTrl = numel(dat_f.trial);
    if nTrl < 1
        continue
    end
    covBase = covBase + compute_pooled_covariance_window(dat_f, baseline_window) * nTrl;
    covStim = covStim + compute_pooled_covariance_window(dat_f, stim_window) * nTrl;
    nTot = nTot + nTrl;
    clear dat_f
end
covStim = covStim / nTot;
covBase = covBase / nTot;
covStim_reg = (1 - lambda) * covStim + lambda * mean(diag(covStim)) * eye(nChans);
covBase_reg = (1 - lambda) * covBase + lambda * mean(diag(covBase)) * eye(nChans);
[W, D] = eig(covStim_reg, covBase_reg);
[evals, ord] = sort(real(diag(D)), 'descend');
W = W(:, ord);
nSearch = min(10, size(W, 2));
[post_idx, front_idx, temp_idx] = region_indices(labels);
sim_template = occipital_template(labels, headmodel, post_idx, front_idx);
filters = nan(nChans, nSearch);
topos = nan(nChans, nSearch);
post_front = nan(nSearch, 1);
post_temp = nan(nSearch, 1);
topo_frac = nan(nSearch, 1);
for ci = 1:nSearch
    w = W(:, ci);
    topo = covStim_reg * w;
    r = corr(topo, sim_template, 'rows', 'complete');
    if ~isnan(r) && r < 0
        w = -w;
        topo = -topo;
    end
    filters(:, ci) = w;
    topos(:, ci) = topo;
    post_s = mean(abs(topo(post_idx)));
    front_s = mean(abs(topo(front_idx)));
    temp_s = mean(abs(topo(temp_idx)));
    post_front(ci) = post_s / max(front_s, eps);
    post_temp(ci) = post_s / max(temp_s, eps);
    topo_abs = abs(topo);
    topo_frac(ci) = max(topo_abs) / max(sum(topo_abs), eps);
end
proxies = estimate_components_artifact_proxies( ...
    filters, dat_per_cond, stim_window, baseline_window, ...
    fs, scan_freqs, 3, '[NO PF]');
spectra = nan(nSearch, numel(scan_freqs));
hf_slope = zeros(nSearch, 1);
for ci = 1:nSearch
    spectra(ci, :) = proxies(ci).mean_pr_spectrum(:)';
    if isfinite(proxies(ci).hf_slope)
        hf_slope(ci) = proxies(ci).hf_slope;
    end
end
[pf_score, ~] = compute_powspctrm_form_laplacian_score_from_spectra(spectra, scan_freqs, band);
finite_core = isfinite(evals(1:nSearch)) & isfinite(post_front) & ...
    isfinite(post_temp) & isfinite(topo_frac);
pass_eig = finite_core & (evals(1:nSearch) >= min_eigval);
pass_space = post_front > 1 & post_temp > 1 & topo_frac <= 0.25 & hf_slope <= 0;
pass_pf = isfinite(pf_score) & (pf_score >= min_pf);
elig_pf = pass_eig & pass_space & pass_pf;
elig_nopf = pass_eig & pass_space;
only_pf = elig_nopf & ~elig_pf;

out.elig_pf = elig_pf;
out.elig_nopf = elig_nopf;
out.only_pf = only_pf;
out.lambda = evals(1:nSearch);
out.pf = pf_score;
out.post_front = post_front;
out.post_temp = post_temp;
out.topo_frac = topo_frac;
out.hf = hf_slope;
out.spectra = spectra;
out.n_pf = sum(elig_pf);
out.n_nopf = sum(elig_nopf);
out.spec_pf = combine_spec(elig_pf, evals(1:nSearch), spectra);
out.spec_nopf = combine_spec(elig_nopf, evals(1:nSearch), spectra);
out.peak_pf = peak_hz_of(scan_freqs, out.spec_pf);
out.peak_nopf = peak_hz_of(scan_freqs, out.spec_nopf);
out.ex50_pf = band_excess_db(scan_freqs, out.spec_pf, 50);
out.ex50_nopf = band_excess_db(scan_freqs, out.spec_nopf, 50);
end

function spec = combine_spec(mask, evals, spectra)
if ~any(mask)
    spec = nan(1, size(spectra, 2));
    return
end
wts = evals(mask);
wts = wts(:)';
wts(~isfinite(wts) | wts <= 0) = 0;
if sum(wts) <= 0
    wts = ones(size(wts));
end
wts = wts / sum(wts);
spec = wts * spectra(mask, :);
end

function pk = peak_hz_of(freq, spec)
pk = NaN;
if isempty(spec) || all(~isfinite(spec))
    return
end
[pk, ~] = pick_tallest_peak(spec, freq, 0, 0);
if ~isfinite(pk)
    mask = freq >= 30 & freq <= 90 & isfinite(spec);
    yy = spec(mask);
    xx = freq(mask);
    [~, ix] = max(yy);
    if ~isempty(ix)
        pk = xx(ix);
    end
end
end

function [post_idx, front_idx, temp_idx] = region_indices(labels)
post_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(O|I|PO|PPO|P)', 'once')), labels));
front_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(Fp|AF|F)', 'once')), labels));
temp_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(T|TP|FT)', 'once')), labels));
end

function tmpl = occipital_template(labels, headmodel, post_idx, front_idx)
nChans = numel(labels);
tmpl = zeros(nChans, 1);
use_lay = isstruct(headmodel) && isfield(headmodel, 'layANThead') && ...
    isfield(headmodel.layANThead, 'label') && isfield(headmodel.layANThead, 'pos');
if use_lay
    lay_labels = headmodel.layANThead.label;
    lay_pos = headmodel.layANThead.pos;
    pos = nan(nChans, 2);
    for ch = 1:nChans
        li = find(strcmp(lay_labels, labels{ch}), 1, 'first');
        if ~isempty(li)
            pos(ch, :) = lay_pos(li, :);
        end
    end
    has = ~any(isnan(pos), 2);
    occ_idx = find(cellfun(@(l) ~isempty(regexp(l, '^(O|I|PO|PPO|P10|P9)', 'once')), labels));
    if any(has(occ_idx)) && any(has(front_idx))
        occ_ctr = mean(pos(occ_idx(has(occ_idx)), :), 1);
        front_ctr = mean(pos(front_idx(has(front_idx)), :), 1);
        d_occ = sum((pos - occ_ctr).^2, 2);
        d_front = sum((pos - front_ctr).^2, 2);
        tmpl = exp(-d_occ / (2 * 0.12^2)) - 0.75 * exp(-d_front / (2 * 0.25^2));
        tmpl(~has) = 0;
    end
end
if all(tmpl == 0)
    tmpl(post_idx) = 1;
    tmpl(front_idx) = -0.75;
end
if std(tmpl) > 0
    tmpl = (tmpl - mean(tmpl)) / std(tmpl);
end
end

function ex = band_excess_db(freq, spec_db, f0)
ex = NaN;
if isempty(spec_db) || all(~isfinite(spec_db))
    return
end
i0 = find(abs(freq - f0) < 0.51, 1, 'first');
neigh = (abs(freq - f0) >= 4 & abs(freq - f0) <= 8);
if isempty(i0) || nnz(neigh) < 4 || ~isfinite(spec_db(i0))
    return
end
ex = spec_db(i0) - mean(spec_db(neigh), 'omitnan');
end

%% Local GED helpers
% Functions this script used to load from the feature extraction helper folder.

function C = compute_pooled_covariance_window(dat, time_window)
% Trial-pooled covariance over a latency window.
% Matches FieldTrip ft_timelockanalysis with covariance='yes', removemean='yes',
% keeptrials='no': per-trial demean, sum(X*X'), divide by sum(nTime-1).
nChan = numel(dat.label);
C = zeros(nChan);
dof = 0;
if isempty(dat) || ~isfield(dat, 'trial') || isempty(dat.trial)
    return;
end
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

function dat_out = select_trials_by_index(dat_in, trl_idx)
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
end

function proxies = estimate_components_artifact_proxies(filters_w, dat_per_cond, stim_window, base_window, fs, scan_freqs, tapsmofrq_hz, cw_prefix)
% Batched component spectrum proxies for one or more GED filters.
% Projects all trials onto all filters, then one multi-channel mtmfft pair
% per window with a shared nextpow2 pad.
if nargin < 8
    cw_prefix = '';
end

nFreq = numel(scan_freqs);
empty_proxy = struct( ...
    'hf_slope', NaN, ...
    'mean_pr_spectrum', nan(1, nFreq), ...
    'n_trials_used', 0);

if isempty(filters_w) || isempty(dat_per_cond)
    proxies = repmat(empty_proxy, 0, 1);
    return;
end
if isvector(filters_w)
    filters_w = filters_w(:);
end
nComp = size(filters_w, 2);
proxies = repmat(empty_proxy, nComp, 1);

band_mask = scan_freqs >= 30 & scan_freqs <= 90;
hf_mask = scan_freqs >= 70 & scan_freqs <= 90;
harm_mask = ismember(round(scan_freqs), [50 60 100]);
if ~any(harm_mask)
    [~, idx50] = min(abs(scan_freqs - 50));
    harm_mask(idx50) = true;
end

n_per_cond = zeros(1, numel(dat_per_cond));
n_guess = 0;
for cond = 1:numel(dat_per_cond)
    dat = dat_per_cond{cond};
    if ~isempty(dat) && isfield(dat, 'trial')
        n_guess = n_guess + numel(dat.trial);
    end
end
stim_seg = cell(n_guess, 1);
base_seg = cell(n_guess, 1);
nTrials = 0;
for cond = 1:numel(dat_per_cond)
    dat = dat_per_cond{cond};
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
        n_per_cond(cond) = n_per_cond(cond) + 1;
    end
end
stim_seg = stim_seg(1:nTrials);
base_seg = base_seg(1:nTrials);
for ci = 1:nComp
    proxies(ci).n_trials_used = nTrials;
end
if nTrials < 4
    return;
end
if ~isfinite(fs) || fs <= 0
    return;
end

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
[p_stim, p_base] = compute_scan_power_mtmfft_ft_pair_trialchans( ...
    stim_trials, base_trials, fs, scan_freqs, tapsmofrq_hz);
if isempty(p_stim) || isempty(p_base)
    return;
end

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
    proxies(ci) = summarize_component_proxy_from_trial_pr( ...
        trial_pr, nTrials, scan_freqs, band_mask, hf_mask, harm_mask, empty_proxy);
end
end

function proxy = summarize_component_proxy_from_trial_pr(trial_pr, nTrials, scan_freqs, band_mask, hf_mask, harm_mask, empty_proxy)
proxy = empty_proxy;
proxy.n_trials_used = nTrials;
if isempty(trial_pr)
    return;
end

% Harmonic and non-harmonic means are the existing validity gate. A component
% keeps a missing spectrum and a missing HF slope unless at least one trial
% passes this check. The stored outputs are the mean spectrum and HF slope.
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
    return;
end
proxy.mean_pr_spectrum = nanmean(trial_pr, 1);

if sum(hf_mask) >= 3
    f_hf = scan_freqs(hf_mask);
    spec_hf = proxy.mean_pr_spectrum(hf_mask);
    xh_full = log(f_hf(:));
    yh_full = log(abs(spec_hf(:)) + eps);
    valid_hf = isfinite(xh_full) & isfinite(yh_full) & ...
        isfinite(spec_hf(:)) & (spec_hf(:) > -inf);
    n_hf = nnz(valid_hf);
    if n_hf >= 3
        xh = xh_full(valid_hf);
        yh = yh_full(valid_hf);
        p = polyfit(xh, yh, 1);
        if isfinite(p(1))
            proxy.hf_slope = p(1);
        end
    end
end
end

function [p_stim, p_base] = compute_scan_power_mtmfft_ft_pair_trialchans(stim_trials, base_trials, fs, scan_freqs, tapsmofrq_hz)
% Stim/baseline mtmfft for multi-channel trials with a shared pad.
% stim_trials{i} and base_trials{i} are [nChan x nTime].
% Returns p_stim/p_base as [nTrials x nChan x nFreq].
% Pad is nextpow2 while that bin is at least as fine as the requested step.
% Shorter data (for example a 300 ms snippet) is padded so the FFT bin
% equals that step, which keeps 1 Hz bins from collapsing onto each other.
nTrials = numel(stim_trials);
nFreq = numel(scan_freqs);
p_stim = nan(nTrials, 0, nFreq);
p_base = nan(nTrials, 0, nFreq);
if nTrials == 0 || numel(base_trials) ~= nTrials || fs <= 0
    return;
end
nChan = size(stim_trials{1}, 1);
p_stim = nan(nTrials, nChan, nFreq);
p_base = nan(nTrials, nChan, nFreq);

max_len = 0;
for tr = 1:nTrials
    max_len = max([max_len, size(stim_trials{tr}, 2), size(base_trials{tr}, 2)]);
end
if max_len < 8
    return;
end
nfft = 2 ^ ceil(log2(max_len));
if numel(scan_freqs) >= 2
    foi_step = min(diff(sort(scan_freqs(:))));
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
p_stim = compute_scan_power_mtmfft_ft_trialchans(stim_trials, fs, scan_freqs, tapsmofrq_hz, pad_sec);
p_base = compute_scan_power_mtmfft_ft_trialchans(base_trials, fs, scan_freqs, tapsmofrq_hz, pad_sec);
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

function [pf_score_vec, pf_deduction_vec, diag] = compute_powspctrm_form_laplacian_score_from_spectra( ...
    mean_pr_spectrum, scan_freqs, analysis_freq_range)
% Spectral peak-form (PF) scores via Laplace-template fit, with multi-peak deduction.
rival_sep_min_hz = 10;
rival_height_ratio_min = 0.90;
deduct_per_rival = 0.05;
deduct_per_rival = max(0, min(1, deduct_per_rival));
nComp = size(mean_pr_spectrum, 1);
pf_score_vec = zeros(nComp, 1);
pf_deduction_vec = zeros(nComp, 1);
diag = struct( ...
    'laplace_r2', zeros(nComp, 1), ...
    'dominant_peak_hz', nan(nComp, 1), ...
    'n_rival_peaks', zeros(nComp, 1));
if isempty(mean_pr_spectrum) || isempty(scan_freqs)
    return;
end
freq_mask = scan_freqs >= 35 & scan_freqs <= 85;
if ~any(freq_mask)
    return;
end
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
    diag.dominant_peak_hz(ci) = dom_hz;

    p0 = [1.0, dom_hz, 6.0];
    lb = [0.20, min(x), 1.0];
    ub = [1.50, max(x), 20.0];
    obj = @(p) mean((y_norm - laplace_template_model(x, p)).^2, 'omitnan');
    opts = optimset('Display', 'off', 'MaxIter', 1000, 'MaxFunEvals', 3000);
    p_est = fminsearch(@(pp) bounded_obj(pp, lb, ub, obj), p0, opts);
    p_est = min(max(p_est, lb), ub);
    y_hat = laplace_template_model(x, p_est);
    r2 = compute_r2_score(y_norm, y_hat);
    diag.laplace_r2(ci) = r2;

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
    [pks, locs] = findpeaks(y_pos, x, 'MinPeakProminence', min_prom, 'MinPeakDistance', 5);
    n_rivals = 0;
    if ~isempty(pks) && numel(pks) >= 2
        pks = pks(:);
        locs = locs(:);
        dom_mask = abs(locs - dom_hz) <= 1e-9;
        if ~any(dom_mask)
            [~, nearest_idx] = min(abs(locs - dom_hz));
            dom_mask = false(size(locs));
            dom_mask(nearest_idx) = true;
        end
        rival_mask = ~dom_mask & ...
            (abs(locs - dom_hz) >= rival_sep_min_hz) & ...
            (pks >= rival_height_ratio_min * dom_amp);
        n_rivals = sum(rival_mask);
    end
    diag.n_rival_peaks(ci) = n_rivals;
    deduct_val = min(r2, n_rivals * deduct_per_rival);
    pf_deduction_vec(ci) = deduct_val;
    pf_score_vec(ci) = max(0, min(1, r2 - deduct_val));
end
pf_score_vec(~isfinite(pf_score_vec)) = 0;
pf_deduction_vec(~isfinite(pf_deduction_vec)) = 0;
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

function v = bounded_obj(p, lb, ub, obj_fun)
% Evaluate obj_fun after clipping parameters to [lb, ub].
p_clip = min(max(p, lb), ub);
v = obj_fun(p_clip);
if ~isfinite(v)
    v = 1e6;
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

function r2 = compute_r2_score(y, yhat)
% Coefficient of determination between observed and predicted values.
if numel(y) ~= numel(yhat)
    r2 = 0;
    return;
end
valid = isfinite(y) & isfinite(yhat);
y = y(valid);
yhat = yhat(valid);
if numel(y) < 3
    r2 = 0;
    return;
end
sse = sum((y - yhat).^2);
sst = sum((y - mean(y)).^2);
if ~isfinite(sst) || sst <= eps
    r2 = 0;
else
    r2 = 1 - (sse / sst);
end
r2 = max(0, min(1, r2));
end
