% Partial code excerpt: ROI-level weighted linear group analysis (GLM contrast)
% Dependencies: HomER2 / fNIRS_toolbox (WeightLinearGroupAnalysis, read_roi_table,
%               function_create_table)
% Inputs expected:
%   - betas_GLM.xlsx (sheet 'betas_contrast_ME', from step04_GLM)
%   - ROI.xlsx (channel-to-ROI anatomical mapping for Left and Right hemispheres)

betas_contrast_table = readtable('betas_GLM.xlsx', 'Sheet', 'betas_contrast_ME');
[L, R, roi_table] = read_roi_table('ROI.xlsx');

output_excel_weighted = 'betas_GLM_ROI_by_subj_weighted.xlsx';
output_excel_by_roi = 'betas_GLM_by_ROI.xlsx';

% Map each channel to its Left (L) and Right (R) ROI index
LR_table = table(L(betas_contrast_table.channel), R(betas_contrast_table.channel), ...
                 'VariableNames', {'L', 'R'});
betas_contrast_table = [betas_contrast_table(:, 1:2), LR_table, betas_contrast_table(:, 3:end)];

% --- 1. Subject-level weighted ROI aggregation ---
table_betas_all = table();

for region = 1:size(roi_table, 1)
    for h = ["L", "R", "A"]  % Left, Right, and All (bilateral)
        if h ~= "A"
            roi_data = betas_contrast_table(betas_contrast_table.(h) == region, :);
        else
            roi_data = [betas_contrast_table(betas_contrast_table.L == region, :); ...
                        betas_contrast_table(betas_contrast_table.R == region, :)];
        end

        writetable(roi_data, output_excel_by_roi, 'Sheet', roi_table{region, 1} + "_" + h);

        subjs = unique(roi_data.subj);
        channels = unique(roi_data.channel);
        betas = [];
        covb = [];
        tbeta = [];

        for s_idx = 1:length(subjs)
            for c_idx = 1:length(channels)
                mask = (roi_data.channel == channels(c_idx)) & (roi_data.subj == subjs(s_idx));
                betas(s_idx, 1, c_idx) = roi_data.betaHBO(mask);
                betas(s_idx, 2, c_idx) = roi_data.betaHBR(mask);
                covb(s_idx, 1, c_idx)  = roi_data.covHBO(mask);
                covb(s_idx, 2, c_idx)  = roi_data.covHBR(mask);
                tbeta(s_idx, 1, c_idx) = roi_data.tContrastHBO(mask);
                tbeta(s_idx, 2, c_idx) = roi_data.tContrastHBR(mask);
            end
        end

        % Weighted linear regression when ROI has multiple channels; direct values for single-channel ROIs
        if size(betas, 3) > 1
            [hbo_betaAvg, hbo_p, hbo_VarChan, hbo_t] = WeightLinearGroupAnalysis(betas(:, 1, :), [], covb(:, 1, :));
            [hbr_betaAvg, hbr_p, hbr_VarChan, hbr_t] = WeightLinearGroupAnalysis(betas(:, 2, :), [], covb(:, 2, :));
        else
            hbo_betaAvg = betas(:, 1, :)';  hbo_p = ones(size(hbo_betaAvg));
            hbo_VarChan = zeros(size(hbo_betaAvg));  hbo_t = tbeta(:, 1, :)';
            hbr_betaAvg = betas(:, 2, :)';  hbr_p = ones(size(hbr_betaAvg));
            hbr_VarChan = zeros(size(hbr_betaAvg));  hbr_t = tbeta(:, 2, :)';
        end

        table_betas = function_create_table([subjs, hbo_betaAvg', hbo_p', hbo_VarChan', hbo_t'], ...
            ["Subj"; "BetaAverageHBO"; "pvalueHBO"; "VarChanHBO"; "tvalueHBO"]);
        table_betas = [table_betas, function_create_table([hbr_betaAvg', hbr_p', hbr_VarChan', hbr_t'], ...
            ["BetaAverageHBR"; "pvalueHBR"; "VarChanHBR"; "tvalueHBR"])];

        table_betas.HBOActived = (table_betas.BetaAverageHBO > 0) & (table_betas.pvalueHBO < 0.05);
        table_betas.HBRActived = (table_betas.BetaAverageHBR < 0) & (table_betas.pvalueHBR < 0.05);
        table_betas.Hemisphere = repmat(h, height(table_betas), 1);
        table_betas.ROI        = repmat(roi_table.roi(region), height(table_betas), 1);
        table_betas.ROIName    = repmat(roi_table.regionName(region), height(table_betas), 1);

        table_betas_all = [table_betas_all; table_betas];
    end
end

table_betas_all.tvalueHBO(table_betas_all.VarChanHBO == 0) = NaN;
table_betas_all.tvalueHBR(table_betas_all.VarChanHBR == 0) = NaN;
table_betas_all = [table_betas_all(:, ["ROI", "ROIName", "Hemisphere"]), table_betas_all(:, 1:end-3)];

for r_id = unique(table_betas_all.ROI)'
    writetable(table_betas_all(table_betas_all.ROI == r_id, :), output_excel_weighted, 'Sheet', r_id);
end

% --- 2. Group-level one-tailed t-tests per ROI and hemisphere ---
varTypes = {'double', 'string', 'string', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double'};
varNames = {'ROI', 'ROIName', 'Hemisphere', ...
            'BetaAverageHBO', 'pvalueHBO', 'tvalueHBO', 'HBOActived', ...
            'BetaAverageHBR', 'pvalueHBR', 'tvalueHBR', 'HBRActived'};
betas_average_table = table('Size', [0 numel(varNames)], 'VariableTypes', varTypes, 'VariableNames', varNames);

for r_id = unique(table_betas_all.ROI)'
    for h = unique(table_betas_all.Hemisphere)'
        sub_tbl = table_betas_all(table_betas_all.ROI == r_id & table_betas_all.Hemisphere == h, :);

        if height(sub_tbl) > 1
            [hhbo, phbo, ~, statshbo] = ttest(sub_tbl.BetaAverageHBO, 0, 'Tail', 'right');
            [hhbr, phbr, ~, statshbr] = ttest(sub_tbl.BetaAverageHBR, 0, 'Tail', 'left');
        else
            hhbo = sub_tbl.HBOActived; phbo = sub_tbl.pvalueHBO; statshbo.tstat = sub_tbl.tvalueHBO;
            hhbr = sub_tbl.HBRActived; phbr = sub_tbl.pvalueHBR; statshbr.tstat = sub_tbl.tvalueHBR;
        end

        row = table(r_id, unique(sub_tbl.ROIName), h, ...
                    mean(sub_tbl.BetaAverageHBO), phbo, statshbo.tstat, hhbo, ...
                    mean(sub_tbl.BetaAverageHBR), phbr, statshbr.tstat, hhbr, ...
                    'VariableNames', varNames);
        betas_average_table = [betas_average_table; row];
    end
end

betas_average_table.ROI = string(betas_average_table.ROI) + " (" + string(betas_average_table.Hemisphere) + ")";
betas_average_table.ROIName = string(betas_average_table.ROIName) + " (" + string(betas_average_table.Hemisphere) + ")";
betas_average_table.Hemisphere = [];

writetable(betas_average_table, output_excel_weighted, 'Sheet', 'All_ROI');