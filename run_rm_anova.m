function [effects, conditional] = run_rm_anova(datares, outcomes)
% Fit the same within-subject design to each outcome and transition direction.
subjects = unique(datares.sbjID);
assert(isequal(subjects, (1:51)'), 'Expected participant IDs 1 through 51.');

columns = {'type_tDCS','type_context','type_congPrevTrial','type_congCurrTrial'};
factors = {'Stimulation','Context','Previous','Current'};
levels = ["Cathodal","Sham"; "MC","MI"; "C","I"; "C","I"];
[stimulation, context, previous, current] = ndgrid(1:2);
design = sortrows([stimulation(:), context(:), previous(:), current(:)]);
within = table;
for f = 1:numel(factors)
    within.(factors{f}) = categorical(levels(f, design(:, f))', levels(f, :));
end

main = cell(2, numel(outcomes));
follow_up = cell(2, numel(outcomes));
for cg = [3 2]
    block = sortrows(datares(datares.type_ColorSeq == cg, :), [{'sbjID'}, columns]);
    assert(isequal(block.sbjID, repelem(subjects, 16)) && ...
        isequal(block{:, columns}, repmat(design, numel(subjects), 1)), ...
        'Expected a complete 16-cell design for each participant in CG%d.', cg);
    for k = 1:numel(outcomes)
        outcome = outcomes{k};
        values = reshape(block.(outcome), 16, [])';
        assert(all(isfinite(values), 'all'), 'A condition mean is missing for %s in CG%d.', outcome, cg);
        main{4-cg, k} = fit_effects(values, within, cg, outcome);

        % The six three-factor interactions condition on one factor other than Current.
        tests = cell(3, 2);
        for f = 1:3
            remaining = setdiff(1:4, f, 'stable');
            term = strjoin(factors(remaining), ':');
            for level = 1:2
                keep = design(:, f) == level;
                fit = fit_effects(values(:, keep), within(keep, remaining), cg, outcome);
                row = fit(fit.Effect == term, :);
                row.FixedFactor = string(factors{f});
                row.FixedLevel = levels(f, level);
                tests{f, level} = row;
            end
        end
        follow_up{4-cg, k} = vertcat(tests{:});
    end
end
effects = vertcat(main{:});
conditional = movevars(vertcat(follow_up{:}), {'FixedFactor','FixedLevel'}, 'Before', 'Effect');
end

function effects = fit_effects(values, within, cg, outcome)
names = "Y" + compose("%02d", 1:width(values));
wide = array2table(values, 'VariableNames', cellstr(names));
formula = names(1) + "-" + names(end) + " ~ 1";
model = fitrm(wide, char(formula), 'WithinDesign', within);
ranova_table = ranova(model, 'WithinModel', strjoin(within.Properties.VariableNames, '*'));

row_names = string(ranova_table.Properties.RowNames);
keep = startsWith(row_names, "(Intercept):");
effect = erase(row_names(keep), "(Intercept):");
[matched, error_row] = ismember("Error(" + effect + ")", row_names);
assert(all(matched), 'A repeated-measures error term is missing.');
ss = ranova_table.SumSq(keep);
eta = ss ./ (ss + ranova_table.SumSq(error_row));
n = nnz(keep);
effects = table(repmat(cg, n, 1), repmat(string(outcome), n, 1), ...
    repmat(height(wide), n, 1), effect, ranova_table.DF(keep), ...
    ranova_table.DF(error_row), ranova_table.F(keep), ranova_table.pValue(keep), ...
    eta, 'VariableNames', {'CG','Outcome','N','Effect','df1','df2','F','p','partial_eta2'});
end
