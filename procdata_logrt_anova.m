function [effects, conditional] = procdata_logrt_anova(processed_file)
% Repeated-measures ANOVA for participant means of trial-level log(RT in ms).

project_dir = fileparts(mfilename('fullpath'));
if nargin < 1
    processed_file = fullfile(project_dir, 'subject_data_proc.xlsx');
end
datares = readtable(processed_file, 'Sheet', 'datares');
[effects, conditional] = run_rm_anova(datares, {'logRT'});

output_file = fullfile(project_dir, 'anova_logRT.xlsx');
writetable(effects, output_file, 'Sheet', 'four_factor', 'WriteMode', 'replacefile');
writetable(conditional, output_file, 'Sheet', 'conditional_interactions');
disp(effects(effects.Effect == "Stimulation:Context:Previous:Current", :));
end
