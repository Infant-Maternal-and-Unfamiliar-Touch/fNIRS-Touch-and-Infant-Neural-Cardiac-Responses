% Partial code excerpt: Cardiac activity (HR and HRV) from fNIRS HbO signals
% Dependencies: fNIRS_toolbox / custom helpers (remove_spikes, Extract_HR_signal_from_fnirs)
% Input expected: 'data_no_filter' cell array (prior to 0.5 Hz low-pass filtering)

fs = 10;         % Sampling frequency (Hz)
fc_low = 1.5;    % High-pass cutoff (90 bpm)
fc_high = 4.0;   % Low-pass cutoff (240 bpm)

indices = find(~cellfun('isempty', data_no_filter));

hr_results = table('Size', , ...
    'VariableTypes', {'int16', 'string', 'double', 'double'}, ...
    'VariableNames', {'subj', 'task', 'HR_median_bpm', 'HRV_P95_P5_bpm'});

for subj = indices
    obj = data_no_filter{subj};
    for task_id = 1:2  % 1 = Mother ('M'), 2 = Unfamiliar ('E')
        task_label = string(ternary(task_id == 1, 'M', 'E'));
        signals = filter_signals(obj, task_id, fc_low, fc_high, fs);

        if ~isempty(signals)
            [hr_median, hrv_iqr95] = compute_block_hr_hrv(signals, fs);
        else
            hr_median = NaN;
            hrv_iqr95 = NaN;
        end

        hr_results = [hr_results; {subj, task_label, hr_median, hrv_iqr95}];
    end
end

% Keep only participants with valid estimates in both conditions (N = 52)
missing_subjs = unique(hr_results.subj(any(ismissing(hr_results), 2)));
hr_results = hr_results(~ismember(hr_results.subj, missing_subjs), :);

% Paired comparisons: Mother vs. Unfamiliar Woman
hr_M  = hr_results.HR_median_bpm(hr_results.task == "M");
hr_E  = hr_results.HR_median_bpm(hr_results.task == "E");
hrv_M = hr_results.HRV_P95_P5_bpm(hr_results.task == "M");
hrv_E = hr_results.HRV_P95_P5_bpm(hr_results.task == "E");

[~, p_hr, ~, stats_hr]   = ttest(hr_M, hr_E, 'Tail', 'right');
[~, p_hrv, ~, stats_hrv] = ttest(hrv_M, hrv_E);

writetable(hr_results, 'BPM_HRV_results.xlsx');

% --- Helper functions ---
function [hr_median, hrv_range] = compute_block_hr_hrv(signals, fs)
    % Extract Welch PSD heart rate series per good channel after 5*MAD spike removal
    all_bpm = [];
    for ch = 1:size(signals, 2)
        s_clean = remove_spikes(signals(:, ch), fs);
        bpm_series = Extract_HR_signal_from_fnirs(s_clean, fs) * 60;
        all_bpm = [all_bpm; bpm_series(:)];
    end
    hr_median = median(all_bpm, 'omitnan');
    hrv_range = prctile(all_bpm, 95) - prctile(all_bpm, 5);
end

function [dc_filt] = bandpass_filter(dc, fc_low, fc_high, fs)
    ord = 4;  % 4th-order zero-phase Butterworth bandpass filter
    Wn = [fc_low, fc_high] / (fs / 2);
    [b, a] = butter(ord, Wn, 'bandpass');
    dc_filt = zeros(size(dc));
    for ch = 1:size(dc, 2)
        dc_filt(:, ch) = filtfilt(b, a, dc(:, ch));
    end
end