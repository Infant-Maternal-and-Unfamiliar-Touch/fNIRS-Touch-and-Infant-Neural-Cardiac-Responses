function [Beta_Contrast, Cov_Contrast] = ...
GLM_Stats_Contrast(obj, C, avoid_channels)
% Computes contrast estimates and covariance for GLM beta
% coefficients.
%
% This function calculates the contrast of beta coefficients
% and the associated covariance matrix for each hemoglobin
% type and channel in the General Linear Model (GLM) analysis.
% Channels specified in `avoid_channels` are skipped.
%
% Inputs:
% C - Contrast matrix to be applied to beta
% coefficients.
% avoid_channels - Vector of channel indices to exclude
% from the calculation.
%
% Outputs:
% Beta_Contrast - Matrix of contrast estimates for each
% channel and hemoglobin type.
% Cov_Contrast - Matrix of contrast covariances for each
% channel and hemoglobin type.
%
% Notes:
% - The contrast matrix `C` is extended to match the size of
% the beta vector if needed, by appending zeros.
% - `Beta_Contrast(Chan_idx, Hb_idx)` holds the contrast
% estimate for channel `Chan_idx` and hemoglobin type
% `Hb_idx`.
% - Channels listed in `avoid_channels` are set to NaN.
% Hemoglobin
%
% 2025-10-02 avoid beta, cov nan (rogerio)
%
for Hb_idx = 1:2
    for Chan_idx = 1:size(obj.dc, 2) % Run for all channels
        Beta_Contrast(Chan_idx, Hb_idx) = nan;
        Cov_Contrast(Chan_idx, Hb_idx) = nan;
        if ~ismember(Chan_idx, avoid_channels) 
            if ~isnan(obj.Stats.betaChan(Chan_idx, Hb_idx, 1)) % avoid beta, cov nan (rogerio)
                Cov_aux = obj.Stats.covb{Chan_idx}{Hb_idx};
                Beta_aux = squeeze(obj.Stats.betaChan(Chan_idx, Hb_idx, :));
                Cs = [C, zeros(1, size(Beta_aux,1) - size(C,2))];
                Beta_Contrast(Chan_idx, Hb_idx) = Cs * Beta_aux;
                Cov_Contrast(Chan_idx, Hb_idx) = Cs * Cov_aux * Cs';
                % disp(Chan_idx);
                % disp(Beta_Contrast);
            end
        end
    end
end
end