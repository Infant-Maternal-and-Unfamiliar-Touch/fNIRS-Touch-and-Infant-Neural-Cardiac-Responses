% Partial code excerpt: Optical density, motion correction, and HbO/HbR conversion
% Dependencies: HomER2 / fNIRS_toolbox (hmrMotionCorrectTDDR_adapted)

% Parameters
Opt_tDDR = 0;         % TDDR motion correction option
Wavelet_iqr = 1;      % Wavelet IQR threshold
ppf = [3 3];          % Partial pathlength factor  
lowpass_value = 0.5;  % Low-pass cutoff frequency (Hz) for neural analysis

% Set wavelet boundary mode for reproducibility
dwtmode('per', 'nodisp');

% Load participant data cell array ('data')
% load('sample_data.mat', '-mat');

for Nsub = AvailableParticipants
    r = data{Nsub};

    % 1. Convert raw intensity to optical density
    dOD = r.Convert2OD();

    % 2. Motion artifact correction (TDDR + Wavelet)
    r.SD.MeasListAct = ones(size(r.d, 2), 1);
    dOD_tDDR = hmrMotionCorrectTDDR_adapted(dOD, r.SD, r.SD.f, Opt_tDDR);
    dODws = r.WaveletCorrection(dOD_tDDR, Wavelet_iqr);

    % 3. Convert optical density to HbO/HbR concentrations
    r.dc = r.Convert2Conc(dODws, ppf);

    % 4a. Parallel branch without 0.5 Hz low-pass (used for cardiac HR/HRV analysis)
    data_no_filter{Nsub} = r;
    data_no_filter{Nsub}.dc = lowpass_detrend(data_no_filter{Nsub}.dc, 0, r.SD.f);

    % 4b. Low-pass filter (0.5 Hz) + linear detrending (used for neural GLM analysis)
    r.dc = lowpass_detrend(r.dc, lowpass_value, r.SD.f);
    data{Nsub} = r;
end

function [dc] = lowpass_detrend(dc, lowpass_value, f)
    for ch = 1:size(dc, 2)
        for hb = 1:size(dc, 3)
            input_signal = dc(:, ch, hb);
            if lowpass_value ~= 0
                filtered_signal = lowpass(input_signal, lowpass_value, f);
            else
                filtered_signal = input_signal;
            end
            dc(:, ch, hb) = detrend(filtered_signal);
        end
    end
end
