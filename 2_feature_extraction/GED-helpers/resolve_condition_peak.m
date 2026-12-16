function [peak_hz, peak_power, note] = resolve_condition_peak( ...
    cond_avg, trial_spectra, scan_freqs, smooth_n, peak_power_halfwidth_hz)
% Condition mean gamma peak, withheld when that peak is not identifiable.
%
% pick_tallest_peak supplies the local maxima. Two further rules apply.
% A maximum within 3 Hz of 30 Hz or 90 Hz is not a candidate. If the
% tallest maximum was on that boundary and an interior maximum exists,
% the tallest interior maximum is kept. If the two leading remaining
% maxima are at least 10 Hz apart and the absolute standardized paired
% trialwise power difference is below 0.5, the condition peak is missing.
% Trial peaks and the combined component peak are not passed through here.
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
    cond_avg, scan_freqs, smooth_n, peak_power_halfwidth_hz);
if isempty(locs) || ~isfinite(raw_hz)
    return;
end

dist_edge = min(abs(locs - search_lo_hz), abs(locs - search_hi_hz));
interior = dist_edge > edge_hz;
if dist_edge(1) <= edge_hz
    if ~any(interior)
        note = 'Condition peak withheld; only a search boundary maximum';
        return;
    end
    locs = locs(interior);
    peak_hz = locs(1);
    peak_power = power_near_peak(cond_avg, scan_freqs, peak_hz, peak_power_halfwidth_hz);
    note = 'Boundary maximum refused; interior peak kept';
else
    peak_hz = raw_hz;
    peak_power = raw_power;
    locs = locs(interior);
end

if isempty(locs) || ~isfinite(peak_hz)
    peak_hz = NaN;
    peak_power = NaN;
    note = 'Condition peak withheld; only a search boundary maximum';
    return;
end

rival_idx = find(abs(locs - peak_hz) >= rival_sep_min_hz, 1, 'first');
if isempty(rival_idx)
    return;
end
z = paired_power_z(trial_spectra, scan_freqs, peak_hz, locs(rival_idx), min_paired_trials);
if isfinite(z) && abs(z) < tie_abs_z
    peak_hz = NaN;
    peak_power = NaN;
    note = 'Condition peak withheld; rival maxima are not separable';
end
end

function peak_power = power_near_peak(y, x, peak_hz, halfwidth_hz)
% Local mean in the same band pick_tallest_peak uses for peak power.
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
    return;
end
band_power = y_use(abs(x_use - peak_hz) <= halfwidth_hz);
band_power = band_power(isfinite(band_power));
if ~isempty(band_power)
    peak_power = mean(band_power);
end
end

function z = paired_power_z(trial_spectra, scan_freqs, hz_a, hz_b, min_n)
z = NaN;
scan_freqs = scan_freqs(:)';
n_freq = numel(scan_freqs);
if isempty(trial_spectra) || n_freq < 3
    return;
end
if size(trial_spectra, 2) ~= n_freq && size(trial_spectra, 1) == n_freq
    trial_spectra = trial_spectra.';
end
if size(trial_spectra, 2) ~= n_freq
    return;
end
[err_a, col_a] = nearest_bin(scan_freqs, hz_a);
[err_b, col_b] = nearest_bin(scan_freqs, hz_b);
if err_a > 0.51 || err_b > 0.51 || col_a == col_b
    return;
end
d = trial_spectra(:, col_a) - trial_spectra(:, col_b);
d = d(isfinite(d));
if numel(d) < min_n
    return;
end
se = std(d) / sqrt(numel(d));
mu = mean(d);
if ~isfinite(se) || se <= eps
    if abs(mu) <= eps
        z = 0;
    end
    return;
end
z = mu / se;
end

function [err, idx] = nearest_bin(scan_freqs, hz)
[err, idx] = min(abs(scan_freqs - hz));
end
