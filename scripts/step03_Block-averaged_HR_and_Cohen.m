% Partial code excerpt: Block-averaged HRF and channel-level Cohen's d analysis
% Dependencies: HomER2 / fNIRS_toolbox (fnirs class, computeActivatedChannel_withTable)
% Input expected: 'data' cell array after channel/participant SCI selection

% --- 1. Subject-level trial averaging ---
fNIRS_Properties.t_baseline = 3;   % Pre-stimulus baseline (s)
fNIRS_Properties.t_recovery = 25;  % Stimulation (15 s) + post-stimulus recovery (10 s)
fNIRS_Properties.duration = 15;    % Touch duration (s)
fNIRS_Properties.StimType = nan;

AvailableParticipants = find(~cellfun(@isempty, data));

for Nsub = AvailableParticipants
    dummy = data{Nsub};
    for Nstim = 1:2  % 1 = Maternal touch (Mae), 2 = Unfamiliar woman touch (Estranha)
        fNIRS_Properties.StimType = Nstim;
        temp = fnirs;
        temp.duration = fNIRS_Properties.duration;

        Stim_array = find(dummy.s(:, fNIRS_Properties.StimType) ~= 0);
        if ~isempty(Stim_array)
            [temp.t, temp.concs] = dummy.CombineTrials(fNIRS_Properties);
            temp = temp.AverageTrials;
        else
            temp.t = (-fNIRS_Properties.t_baseline:0.1:fNIRS_Properties.t_recovery)';
            temp.concs = nan(size(temp.t, 1), size(dummy.dc, 2), 3, 1);
            temp.hrf = nan(size(temp.t, 1), size(dummy.dc, 2), 3);
        end
        data{Nsub}.fnirs{Nstim} = temp;
    end
end

% --- 2. Group-level grand average and Cohen's d activation tables ---
t0 = -3;  % Baseline window [-3, 0] s
t1 = 15;  % Task window ]0, 15] s

for idx = 1:length(AvailableParticipants)
    Nsub = AvailableParticipants(idx);
    Hb_all_Mae(:, :, :, idx) = data{Nsub}.fnirs{1}.hrf;
    Hb_all_Estranha(:, :, :, idx) = data{Nsub}.fnirs{2}.hrf;
end

t = data{AvailableParticipants(1)}.fnirs{1}.t;

% Grand averages across participants
Hb_Mae_avg = mean(Hb_all_Mae, 4, 'omitnan');
Hb_Estranha_avg = mean(Hb_all_Estranha, 4, 'omitnan');

% Baseline and task time indices for standard deviation calculation
bp = find(t > t0 & t <= 0);
tp = find(t > 2 & t <= t1);

% Channel activation and Cohen's d
[~, cohen_table_Mae] = computeActivatedChannel_withTable(Hb_Mae_avg(:, :, 1), Hb_Mae_avg(:, :, 2), t, t0, t1);
[~, cohen_table_Estranha] = computeActivatedChannel_withTable(Hb_Estranha_avg(:, :, 1), Hb_Estranha_avg(:, :, 2), t, t0, t1);

% Compute HbO standard deviations for task (S) and baseline (B) periods
for ch = 1:size(Hb_all_Mae, 2)
    tp_std_Mae(ch) = std(reshape(Hb_all_Mae(tp, ch, 1, :), [], 1));
    bp_std_Mae(ch) = std(reshape(Hb_all_Mae(bp, ch, 1, :), [], 1));

    tp_std_Est(ch) = std(reshape(Hb_all_Estranha(tp, ch, 1, :), [], 1));
    bp_std_Est(ch) = std(reshape(Hb_all_Estranha(bp, ch, 1, :), [], 1));
end

cohen_table_Mae.HBOSstd = tp_std_Mae';
cohen_table_Mae.HBOBstd = bp_std_Mae';
cohen_table_Estranha.HBOSstd = tp_std_Est';
cohen_table_Estranha.HBOBstd = bp_std_Est';

% Format activation flags and channel labels
cohen_table_Mae = format_cohen_table(cohen_table_Mae, data{AvailableParticipants(1)}.SD.MeasList(1:28, :));
cohen_table_Estranha = format_cohen_table(cohen_table_Estranha, data{AvailableParticipants(1)}.SD.MeasList(1:28, :));

% Export results table
output_excel = 'HRF_Active_Cohen.xlsx';
writetable(cohen_table_Mae, output_excel, 'Sheet', 'Actived Mae');
writetable(cohen_table_Estranha, output_excel, 'Sheet', 'Actived Estranha');

function tbl = format_cohen_table(tbl, meas_list)
    tbl.ACTIVED(tbl.Actived == 1) = "True";
    tbl.ACTIVED(tbl.Actived == 0) = "False";
    tbl = removevars(tbl, 'Actived');

    sources = string(meas_list(:, 1));
    detectors = string(meas_list(:, 2));
    channels = string((1:size(meas_list, 1))');
    labels = "S" + sources + "-D" + detectors + "-" + channels;

    tbl = [table(labels, 'VariableNames', {'Channel'}), tbl];
    tbl = tbl(:, {'Channel', 'HBO S mean', 'HBO B mean', 'HBOSstd', 'HBOBstd', 'dCohen HBO', 'dCohen HBR', 'ACTIVED'});
end