function [datares, datares_inte, trials] = loaddata(raw_file, processed_file)
% Prepare participant-level summaries and the trial-level RT input for R.

project_dir = fileparts(mfilename('fullpath'));
if nargin < 1
    raw_file = fullfile(project_dir, 'subject_data_all.xlsx');
end
if nargin < 2
    processed_file = fullfile(project_dir, 'subject_data_proc.xlsx');
end

trials = readtable(raw_file, 'Sheet', 'data_raw');
order = {'sbjID','info_day','info_sessionNum','info_trialNum'};
trials = sortrows(trials, order);
assert(~isempty(trials) && all(ismember(trials.type_congCurrTrial, [1 2])) && ...
    all(ismember(trials.sti_color, 1:4)), 'Invalid trial coding in data_raw.');
assert(isequal(unique(trials.sbjID), (1:51)'), 'Expected participant IDs 1 through 51.');

% Use the true predecessor within a formal block, before applying any filters.
block_keys = trials{:, order(1:3)};
first = [true; any(diff(block_keys, 1, 1) ~= 0, 2)];
trial_num = trials.info_trialNum;
assert(all(trial_num(first) == 1) && all(first | [false; diff(trial_num) == 1]), ...
    'Each formal block must start at trial 1 and proceed without gaps or duplicates.');

current = trials.type_congCurrTrial;
previous = [NaN; current(1:end-1)];
previous(first) = NaN;
color_set = 1 + (trials.sti_color >= 3);
previous_color_set = [NaN; color_set(1:end-1)];
previous_color_set(first) = NaN;
trials.type_congPrevTrial = previous;
trials.type_ColorSeq = previous_color_set + 2*(color_set - 1);
assert(all(ismember(trials.type_ColorSeq(~first), [2 3])), ...
    'Formal stimulus color sets should alternate within each block.');

% The predecessor needs to be correct. Its RT is not screened.
correct = trials.correct == 1;
previous_correct = [false; correct(1:end-1)] & ~first;
rt = trials.rt;
trials.validACC = previous_correct & (rt > 0.2 | isnan(rt));
trials.validRT = trials.validACC & correct & isfinite(rt);
trials.correctACC = trials.validACC & correct;

% Pool eligible trials across the three formal blocks before taking each mean.
% Compute the log of each RT in ms before averaging on the log scale.
rt_ms = nan(height(trials), 1);
rt_ms(trials.validRT) = 1000*rt(trials.validRT);
keys = {'sbjID','type_ColorSeq','type_tDCS','type_context', ...
    'type_congPrevTrial','type_congCurrTrial'};
[group, datares] = findgroups(trials(:, keys));
datares.rt_ms = splitapply(@(x) mean(x, 'omitnan'), rt_ms, group);
datares.logRT = splitapply(@(x) mean(x, 'omitnan'), log(rt_ms), group);
datares.nRT = splitapply(@sum, double(trials.validRT), group);
datares.nACC = splitapply(@sum, double(trials.validACC), group);
datares.nCorrect = splitapply(@sum, double(trials.correctACC), group);
datares.acc = datares.nCorrect ./ datares.nACC;
datares.nTransitions = splitapply(@numel, rt, group);

datares_inte = conflict_effects(datares, keys(1:4));
if strlength(string(processed_file)) > 0
    writetable(datares, processed_file, 'Sheet', 'datares', 'WriteMode', 'replacefile');
    writetable(datares_inte, processed_file, 'Sheet', 'datares_inte');
    rt_columns = [order, {'type_ColorSeq','type_tDCS','type_context', ...
        'type_congPrevTrial','type_congCurrTrial'}];
    model_trials = trials(trials.validRT, rt_columns);
    model_trials.Properties.VariableNames = [order, ...
        {'CG','Stimulation','Context','Previous','Current'}];
    model_trials.RT_ms = rt_ms(trials.validRT);
    writetable(model_trials, fullfile(fileparts(processed_file), 'subject_data_lmm.csv'));
end
fprintf('Prepared %d participant-condition cells.\n', height(datares));
end

function result = conflict_effects(datares, keys)
% Cell order within each group is cC, cI, iC, iI.
datares = sortrows(datares, [keys, {'type_congPrevTrial','type_congCurrTrial'}]);
[group, result] = findgroups(datares(:, keys));
outcomes = {'rt_ms','logRT','acc'};
for k = 1:numel(outcomes)
    name = outcomes{k};
    values = datares.(name);
    ce_c = splitapply(@(x) x(2) - x(1), values, group);
    ce_i = splitapply(@(x) x(4) - x(3), values, group);
    if strcmp(name, 'acc')
        ce_c = -ce_c;
        ce_i = -ce_i;
    end
    result.([name '_CE_PreC']) = ce_c;
    result.([name '_CE_PreI']) = ce_i;
    result.([name '_CSE']) = ce_c - ce_i;
end
end
