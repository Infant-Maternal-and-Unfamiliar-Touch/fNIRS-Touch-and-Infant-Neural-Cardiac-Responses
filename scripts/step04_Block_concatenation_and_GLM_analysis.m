% Partial code excerpt: Block concatenation and GLM analysis (Mother vs. Unfamiliar)
% Dependencies: HomER2 / fNIRS_toolbox (GLM_Prewhitening, GLM_Stats_Contrast,
%               function_create_table, perform_ttest)
% Input expected: 'data' cell array after channel and participant SCI selection

% --- 1. Block selection, mean-alignment, and condition concatenation ---
for subj = 1:size(data, 2)
    if ~isempty(data{subj})
        % Subtract block-wise mean and align condition means before concatenating
        % (signals_stims{subj}.dc_n{1} = Mother, signals_stims{subj}.dc_n{2} = Unfamiliar)
        signals_stims{subj}.dc_all = [];
        for ch = 1:size(signals_stims{subj}.dc{1}, 2)
            for h = 1:size(signals_stims{subj}.dc{1}, 3)
                a = signals_stims{subj}.dc_n{1}(:, ch, h);
                if size(signals_stims{subj}.dc_n, 2) == 2
                    b = signals_stims{subj}.dc_n{2}(:, ch, h);
                else
                    b = [];
                end
                ab = [a; b];
                a = a - mean(a, 'omitnan') + mean(ab, 'omitnan');
                b = b - mean(b, 'omitnan') + mean(ab, 'omitnan');
                signals_stims{subj}.dc_all(:, ch, h) = [a; b];
            end
        end

        % Rebuild time vector and stimulus onsets for concatenated series
        data2{subj} = data{subj};
        data2{subj}.dc = signals_stims{subj}.dc_all;
        f = 1;
        data2{subj}.t = (0:1/f:(size(signals_stims{subj}.dc_all, 1)/f - 1/f))';
        data2{subj}.d = zeros(size(data2{subj}.t, 1), size(data{subj}.d, 2));

        nr_stim1 = size(signals_stims{subj}.dc{1}, 1) / t_len;
        marks = -t0:t_len:size(data2{subj}.t, 1);
        data2{subj}.s = zeros(size(data2{subj}.t, 1), 2);
        data2{subj}.s(marks(1:nr_stim1), 1) = 1;
        if size(signals_stims{subj}.dc_n, 2) == 2
            data2{subj}.s(marks(nr_stim1+1:end), 2) = 1;
        end
        data2{subj}.aux = data2{subj}.s;
    end
end
data = data2;

% --- 2. Subject-level GLM (prewhitening + robust regression) and contrast [1, -1] ---
options = optimoptions('fminunc', 'MaxIterations', 1000);
tempo = 25;  % Task + recovery window (s)

beta_group = [];
covb_group = [];
beta_contrast_group = [];
covb_contrast_group = [];
t_contrast_group = [];
subj_included = [];

for subj = 1:size(data, 2)
    if ~isempty(data{subj}) && ~isempty(find(data{subj}.s(:, 1) ~= 0, 1))
        obj = data{subj};
        subj_included = [subj_included; subj];

        has_unfamiliar = ~isempty(find(obj.s(:, 2) ~= 0, 1));
        if ~has_unfamiliar
            save_s = obj.s;
            obj.s = obj.s(:, 1);
        end

        % Run GLM with autoregressive prewhitening and IRLS robust regression
        obj = GLM_Prewhitening(obj, {tempo, tempo}, [], [], [], [], [], 4);
        beta = obj.Stats.betaChan;
        pValue = obj.Stats.pValue;
        covb = obj.Stats.covb;

        if ~has_unfamiliar
            obj.s = save_s;
            beta(:, :, 2) = NaN;
        end

        beta_group = cat(4, beta_group, beta);
        covb_group = cat(3, covb_group, covb);

        % Compute Mother > Unfamiliar contrast [1, -1] when both conditions exist
        if has_unfamiliar
            [beta_contrast, covb_contrast] = GLM_Stats_Contrast(obj, [1, -1], []);
            beta_contrast_group = cat(3, beta_contrast_group, beta_contrast);
            covb_contrast_group = cat(3, covb_contrast_group, covb_contrast);
            t_contrast_group = cat(3, t_contrast_group, beta_contrast ./ sqrt(covb_contrast));
        end
    end
end

% --- 3. Export channel-level betas and group contrast results ---
output_excel = 'betas_GLM.xlsx';
stim_labels = ["M"; "E"];

for stim = 1:size(stim_labels, 1)
    betas_channels_by_subj = [];
    for subjk = 1:size(beta_group, 4)
        beta = beta_group(:, :, stim, subjk);
        for i = 1:size(beta, 1)
            actived = double(beta(i, 1) > 0 && beta(i, 2) < 0 && pValue(i, 1) <= 0.05 && pValue(i, 2) <= 0.05);
            betas_channels_by_subj = [betas_channels_by_subj; subj_included(subjk), i, beta(i, 1), beta(i, 2), pValue(i, 1), pValue(i, 2), actived];
        end
    end
    col_names = ["subj"; "channel"; "beta HBO"; "beta HBR"; "p-value-bHBO"; "p-value-bHBR"; "actived"];
    table_all = function_create_table(betas_channels_by_subj, col_names);
    table_ativos = function_create_table(betas_channels_by_subj(betas_channels_by_subj(:, end) == 1, :), col_names);
    writetable(table_all, output_excel, 'Sheet', "betas_" + stim_labels(stim));
    writetable(table_ativos, output_excel, 'Sheet', "betas_" + stim_labels(stim) + "_actived");
end

betas_contrast_by_subj = [];
for subjk = 1:size(beta_contrast_group, 3)
    beta = beta_contrast_group(:, :, subjk);
    covb = covb_contrast_group(:, :, subjk);
    t_contrast = t_contrast_group(:, :, subjk);
    for i = 1:size(beta, 1)
        betas_contrast_by_subj = [betas_contrast_by_subj; subj_included(subjk), i, beta(i, 1), beta(i, 2), covb(i, 1), covb(i, 2), t_contrast(i, 1), t_contrast(i, 2)];
    end
end

table_contrast = function_create_table(betas_contrast_by_subj, ["subj"; "channel"; "beta HBO"; "beta HBR"; "cov HBO"; "cov HBR"; "t contrast HBO"; "t contrast HBR"]);
writetable(table_contrast, output_excel, 'Sheet', "betas_contrast_MC");

table_ttest_HBO = perform_ttest(table_contrast, 'beta HBO', 'right');
table_ttest_HBO.Properties.VariableNames = {'channel', 'mean_bHBO', 't_bHBO', 'p_value_bHBO', 'test_result_bHBO'};
table_ttest_HBR = perform_ttest(table_contrast, 'beta HBR', 'left');
table_ttest_HBR.Properties.VariableNames = {'channel', 'mean_bHBR', 't_bHBR', 'p_value_bHBR', 'test_result_bHBR'};

table_ttest = [table_ttest_HBO, table_ttest_HBR(:, {'mean_bHBR', 't_bHBR', 'p_value_bHBR', 'test_result_bHBR'})];
table_ttest.hbo_hbr_test = double((table_ttest.test_result_bHBO == 1) & (table_ttest.test_result_bHBR == 1));
writetable(table_ttest, output_excel, 'Sheet', "betas_contrast_test_group");