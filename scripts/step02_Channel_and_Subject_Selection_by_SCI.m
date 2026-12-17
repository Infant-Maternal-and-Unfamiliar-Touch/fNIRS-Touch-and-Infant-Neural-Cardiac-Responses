% Partial code excerpt: Channel and participant quality selection using SCI
% Dependencies: HomER2 / fNIRS_toolbox (ComputeScalpCouplingIndex_by_block)
% Inputs expected from previous preprocessing step:
%   - data: cell array of participant structs (with .dc concentrations)
%   - dODws_array: cell array of motion-corrected optical density signals

% Parameters
threshold = 0.7;                       % Minimum SCI threshold for good channels
perc_channels = 2/3;                   % Minimum proportion of good channels per participant
config.SCI_freq_range = [1.333333 3];  % Cardiac band in Hz (80-180 bpm for infants)
config.time_pre = 3;                   % Pre-stimulus baseline (s)
config.time_pos = 25;                  % Stimulation (15 s) + post-stimulus baseline (10 s)

% Identify available participants
AvailableParticipants = find(~cellfun(@isempty, data));
total_ch = size(data{AvailableParticipants(1)}.dc, 2);
min_good_channels = ceil(perc_channels * total_ch);

SCI_matrix = nan(length(AvailableParticipants), total_ch);

for idx = 1:length(AvailableParticipants)
    Nsub = AvailableParticipants(idx);
    r = data{Nsub};

    % 1. Compute SCI per valid trial on motion-corrected optical density
    [SCI_avg, ~] = ComputeScalpCouplingIndex_by_block(r, dODws_array{Nsub}, config);
    SCI_matrix(idx, :) = SCI_avg';

    % 2. Exclude bad channels (SCI < 0.7) by setting them to NaN
    r.SD.BadChannels = find(SCI_avg < threshold);
    r.dc(:, r.SD.BadChannels, :) = nan;

    % 3. Exclude participants with fewer than 2/3 good-quality channels
    n_good_channels = total_ch - sum(any(isnan(r.dc(:, :, 1)), 1));
    if n_good_channels < min_good_channels
        data{Nsub} = [];
    else
        data{Nsub} = r;
    end
end