function [SCI_avg, SCI_by_block] = ...
    ComputeScalpCouplingIndex_by_block(obj, dOD, config)
% Computes the Scalp Coupling Index (SCI) for each block of data.
%
% This function calculates the SCI for each stimulus block, based on 
% the correlation of optical density signals between low and high 
% wavelengths across measurement channels. It also applies a Fisher z 
% transformation to compute the average SCI for each channel.
%
% Inputs:
%   obj        - NIRS data object containing measurement data, 
%                source-detector configurations, and stimulus markers.
%   dOD        - Optical density data (time x channels).
%   config     - Configuration structure with fields:
%                - `SCI_freq_range`: Frequency range for bandpass filtering.
%                - `time_pre`: Duration (in seconds) of pre-stimulus data.
%                - `time_pos`: Duration (in seconds) of post-stimulus data.
%
% Outputs:
%   SCI          - Scalp Coupling Index (channels x blocks), representing 
%                  the correlation between low and high wavelengths for 
%                  each block.
%   SCI_by_block - Average SCI (channels x 1), computed using Fisher's 
%                  z-transformation.
%
% Notes:
%   - Low and high wavelengths are identified based on the `MeasList` 
%     field of the input object.
%   - Bandpass filtering is applied to the data before computing 
%     correlations.
%   - Stimulus blocks are defined by the stimulus markers in `obj.s`.



% Apply bandpass filtering to the dOD data
dOD_filtered = obj.BPFilter(dOD, config.SCI_freq_range);

% Normalize the filtered data by its maximum value
dOD_filtered = dOD_filtered ./ max(dOD_filtered);

% Identify low and high wavelength indices
IndexL = find(obj.SD.MeasList(:, 4) == 1);
IndexH = find(obj.SD.MeasList(:, 4) == max(obj.SD.MeasList(:, 4)));

% Define pre- and post-stimulus frame counts
frame_pre = round(config.time_pre * obj.SD.f);
frame_pos = round(config.time_pos * obj.SD.f);

% Identify stimulus markers
lst_stims = find(sum(obj.s, 2) == 1);

% Loop through each stimulus to calculate SCI
for N_stim_idx = 1:size(lst_stims, 1)
    ref_frame = lst_stims(N_stim_idx);

    % Extract frames corresponding to the block
    frames_block = ref_frame - frame_pre : ref_frame + frame_pos;

    % Extract data for the current block
    data_block = dOD_filtered(frames_block, :);

    % Compute correlation for each channel
    for Nchannel = 1:size(IndexL, 1)
        C = corrcoef(data_block(:, IndexL(Nchannel)), ...
                     data_block(:, IndexH(Nchannel)));
        SCI_by_block(Nchannel, N_stim_idx) = C(1, 2);
    end
end

% Apply Fisher's z-transformation
SCI_z = atanh(SCI_by_block);

% Compute the average SCI for each channel
SCI_z_avg = mean(SCI_z, 2);

% Inverse Fisher's z-transformation to obtain average SCI
SCI_avg = tanh(SCI_z_avg);

end


