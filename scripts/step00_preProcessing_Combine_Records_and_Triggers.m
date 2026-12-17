% Partial code excerpt: Combine individual .lob recordings and map condition triggers
% Inputs expected:
%   - Individual .lob files containing raw fNIRS data structs
%   - MC_triggers.mat containing 'mae' (Mother) and 'estranha' (Unfamiliar) trigger indices

% excluded_subjects = [2];  % Excluded prior to preprocessing (eligibility criteria)

load('MC_triggers.mat', '-mat');  % Loads 'mae' and 'estranha' cell arrays
files = dir('*.lob');
data = {};

for i = 1:size(files, 1)
    data_load = load(files(i).name, '-mat');
    r = data_load.data;

    % Extract participant ID from filename
    subj_parts = split(files(i).name, '.');
    subj = str2double(subj_parts{1}(end-2:end));

    if ~ismember(subj, excluded_subjects)
        % Correct negative raw light intensity values before OD conversion
        lst = find(r.d < 0);
        if ~isempty(lst)
            r.d(lst) = -1 * r.d(lst);
        end

        % Reorganize stimulus vector into 2 columns: 1 = Mother, 2 = Unfamiliar
        s_new = zeros(size(r.s, 1), 2);
        lst_trigger = find(r.s == 1);

        if ~isempty(mae{subj})
            s_new(lst_trigger(mae{subj}), 1) = 1;
        end
        if ~isempty(estranha{subj})
            s_new(lst_trigger(estranha{subj}), 2) = 1;
        end

        r.s = s_new;
        data{subj} = r;
    end
end

% Save combined dataset for downstream preprocessing
save('combined_subjects_sample.mat', 'data');