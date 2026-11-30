%% VGAT Subtype Colocalization Analysis using Fisher's Exact Test
% This script tests for preferential colocalization between alpha1/alpha5
% and specific VGAT+ subtypes within soma-dendrite compartments
% CORRECTED VERSION: Results table now split by area to match visualizations
clc; clear;close all;

%% Load Data
% For A1 analysis
% % data = readtable('countsProportions_allData_withA1overlap.csv');
data = readtable('test_countProportions_a1only.csv');

% For A5 analysis
% data = readtable('countsProportions_allData_withA5overlap.csv');
% data = readtable('test_countProportions_a5only.csv');

VarNames = data.Properties.VariableNames;

%% Determine which alpha we're analyzing (A1 or A5)
if any(contains(VarNames, 'A5'))
    alpha = 'A5';
    alpha_full = 'Alpha5';
else
    alpha = 'A1';
    alpha_full = 'Alpha1';
end
fprintf('Analyzing %s colocalization data...\n\n', alpha_full);

%% Define compartments and VGAT subtypes
compartments = {'Distal Dendrite', 'Proximal Dendrite', 'Soma'};
compartment_labels = {'distalDendrite', 'proximalDendrite', 'soma'};
vgat_subtypes = {'VGAT Only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
vgat_column_suffixes = {'VGATonly', 'CBVGAT', 'PVVGAT', 'CBPVVGAT'};

%% Get unique areas
unique_areas = unique(data.Area);
n_areas = length(unique_areas);

%% Initialize results storage
results_table = table();
result_idx = 1;

%% Perform Fisher's Exact Test for each AREA, compartment, and subtype
for area_idx = 1:n_areas
    area_name = unique_areas{area_idx};
    
    fprintf('\n========================================\n');
    fprintf('AREA: %s\n', area_name);
    fprintf('========================================\n\n');
    
    % Filter data for this area
    area_data = data(strcmpi(data.Area, area_name), :);
    
    if isempty(area_data)
        fprintf('Warning: No data found for area "%s"\n\n', area_name);
        continue;
    end
    
    for comp_idx = 1:3
        comp_label = compartment_labels{comp_idx};
        comp_name = compartments{comp_idx};
        
        % Filter rows for this area and compartment
        area_comp_data = area_data(strcmpi(area_data.Compartment, comp_label), :);
        
        if isempty(area_comp_data)
            fprintf('Warning: No data found for area "%s", compartment "%s"\n\n', ...
                    area_name, comp_name);
            continue;
        end
        
        fprintf('=== %s - %s ===\n', area_name, comp_name);
        
        % Calculate totals for this area-compartment combination
        % Total VGAT puncta of each subtype
        total_vgat_only = sum(area_comp_data.totalVGATonly, 'omitnan');
        total_cb_vgat = sum(area_comp_data.totalCBVGAT, 'omitnan');
        total_pv_vgat = sum(area_comp_data.totalPVVGAT, 'omitnan');
        total_cbpv_vgat = sum(area_comp_data.totalCBPVVGAT, 'omitnan');
        
        % Total alpha+ puncta of each VGAT subtype
        total_alpha_vgat_only = sum(area_comp_data.(['total' alpha 'VGATonly']), 'omitnan');
        total_alpha_cb_vgat = sum(area_comp_data.(['total' alpha 'CBVGAT']), 'omitnan');
        total_alpha_pv_vgat = sum(area_comp_data.(['total' alpha 'PVVGAT']), 'omitnan');
        total_alpha_cbpv_vgat = sum(area_comp_data.(['total' alpha 'CBPVVGAT']), 'omitnan');
        
        % Store in arrays for easier processing
        total_vgat_subtypes = [total_vgat_only, total_cb_vgat, total_pv_vgat, total_cbpv_vgat];
        total_alpha_subtypes = [total_alpha_vgat_only, total_alpha_cb_vgat, ...
                                 total_alpha_pv_vgat, total_alpha_cbpv_vgat];
        
        % Total VGAT and alpha+VGAT
        total_vgat_all = sum(total_vgat_subtypes);
        total_alpha_vgat_all = sum(total_alpha_subtypes);
        
        fprintf('Total VGAT+ puncta: %d\n', total_vgat_all);
        fprintf('Total %s+VGAT+ puncta: %d (%.1f%%)\n\n', alpha, ...
                total_alpha_vgat_all, 100*total_alpha_vgat_all/total_vgat_all);
        
        % Test each VGAT subtype
        for subtype_idx = 1:4
            subtype_name = vgat_subtypes{subtype_idx};
            
            % Build 2x2 contingency table:
            %                    This Subtype    Other Subtypes
            % alpha+VGAT+       a               b
            % alpha-VGAT+       c               d
            
            a = total_alpha_subtypes(subtype_idx);  % alpha+ AND this subtype
            b = total_alpha_vgat_all - a;           % alpha+ AND other subtypes
            c = total_vgat_subtypes(subtype_idx) - a; % alpha- AND this subtype
            d = (total_vgat_all - total_alpha_vgat_all) - c; % alpha- AND other subtypes
            
            contingency_table = [a, b; c, d];
            
            % Perform Fisher's exact test
            [~, p_value, stats] = fishertest(contingency_table);
            odds_ratio = stats.OddsRatio;
            ci_lower = stats.ConfidenceInterval(1);
            ci_upper = stats.ConfidenceInterval(2);
            
            % Calculate observed proportions
            prop_alpha_pos = a / (a + c); % Proportion of this subtype that is alpha+
            prop_alpha_neg = c / (a + c); % Proportion of this subtype that is alpha-
            prop_in_alpha = a / total_alpha_vgat_all; % Proportion of alpha+ that is this subtype
            prop_expected = total_vgat_subtypes(subtype_idx) / total_vgat_all; % Expected proportion
            
            % Determine enrichment/depletion
            if odds_ratio > 1
                enrichment = 'Enriched';
            elseif odds_ratio < 1
                enrichment = 'Depleted';
            else
                enrichment = 'No change';
            end
            
            % Display results
            fprintf('  %s:\n', subtype_name);
            fprintf('    Contingency Table:\n');
            fprintf('                       %s      Other Subtypes\n', subtype_name);
            fprintf('      %s+VGAT+     %4d          %4d\n', alpha, a, b);
            fprintf('      %s-VGAT+     %4d          %4d\n', alpha, c, d);
            fprintf('    \n');
            fprintf('    Fisher Exact p-value: %.4f %s\n', p_value, get_significance_stars(p_value));
            fprintf('    Odds Ratio: %.3f (95%% CI: %.3f - %.3f)\n', odds_ratio, ci_lower, ci_upper);
            fprintf('    Enrichment: %s\n', enrichment);
            fprintf('    Observed in %s+: %.1f%% (expected: %.1f%%)\n', alpha, ...
                    100*prop_in_alpha, 100*prop_expected);
            fprintf('    %s+VGAT+ rate for this subtype: %.1f%%\n\n', alpha, 100*prop_alpha_pos);
            
            % Store results in table
            results_table.Area{result_idx} = area_name;
            results_table.Compartment{result_idx} = comp_name;
            results_table.VGAT_Subtype{result_idx} = subtype_name;
            results_table.alpha{result_idx} = alpha_full;
            results_table.n_alphaPos_ThisSubtype(result_idx) = a;
            results_table.n_alphaPos_OtherSubtypes(result_idx) = b;
            results_table.n_alphaNeg_ThisSubtype(result_idx) = c;
            results_table.n_alphaNeg_OtherSubtypes(result_idx) = d;
            results_table.Total_ThisSubtype(result_idx) = a + c;
            results_table.Total_alphaPos(result_idx) = a + b;
            results_table.P_Value(result_idx) = p_value;
            results_table.Odds_Ratio(result_idx) = odds_ratio;
            results_table.CI_Lower(result_idx) = ci_lower;
            results_table.CI_Upper(result_idx) = ci_upper;
            results_table.Enrichment{result_idx} = enrichment;
            results_table.Prop_In_alphaPos(result_idx) = prop_in_alpha;
            results_table.Prop_Expected(result_idx) = prop_expected;
            results_table.alphaPos_Rate_ThisSubtype(result_idx) = prop_alpha_pos;
            
            result_idx = result_idx + 1;
        end
        
        fprintf('\n');
    end
end

%% Multiple comparison correction using Benjamini-Hochberg (FDR)
% Total number of tests = n_areas × 3 compartments × 4 subtypes
n_tests = height(results_table);
% Sort p-values in ascending order and keep track of original indices
[sorted_p, sort_idx] = sort(results_table.P_Value);

% Calculate Benjamini-Hochberg critical values
% For each test i (ranked from smallest to largest p-value):
% Reject H0 if p(i) <= (i/m) * alpha, where m = total tests, alpha = 0.05
bh_critical_values = (1:n_tests)' / n_tests * 0.05;

% Find the largest i where p(i) <= (i/m)*alpha
% All tests up to and including this i are significant
significant_bh = sorted_p <= bh_critical_values;

% Calculate adjusted p-values (q-values)
% q(i) = min(p(i) * m/i, q(i+1))
adjusted_p = zeros(n_tests, 1);
adjusted_p(n_tests) = sorted_p(n_tests);
for i = (n_tests-1):-1:1
    adjusted_p(i) = min(sorted_p(i) * n_tests / i, adjusted_p(i+1));
end
adjusted_p = min(adjusted_p, 1); % Cap at 1

% Reorder to match original order
results_table.P_Value_BH = zeros(n_tests, 1);
results_table.P_Value_BH(sort_idx) = adjusted_p;
 
% Add significance flags
results_table.Significant_Uncorrected = results_table.P_Value < 0.05;
results_table.Significant_BH = results_table.P_Value_BH < 0.05;

%% Display summary
fprintf('\n====================================\n');
fprintf('SUMMARY OF SIGNIFICANT FINDINGS\n');
fprintf('====================================\n\n');

fprintf('Uncorrected (p < 0.05):\n');
sig_uncorrected = results_table(results_table.Significant_Uncorrected, :);
if height(sig_uncorrected) > 0
    for i = 1:height(sig_uncorrected)
        fprintf('  %s - %s - %s: p=%.4f, OR=%.2f, %s\n', ...
                sig_uncorrected.Area{i}, ...
                sig_uncorrected.Compartment{i}, ...
                sig_uncorrected.VGAT_Subtype{i}, ...
                sig_uncorrected.P_Value(i), ...
                sig_uncorrected.Odds_Ratio(i), ...
                sig_uncorrected.Enrichment{i});
    end
else
    fprintf('  None\n');
end

fprintf('\nBenjamini-Hochberg corrected (q < 0.05):\n');
sig_bh = results_table(results_table.Significant_BH, :);
if height(sig_bh) > 0
    for i = 1:height(sig_bh)
         fprintf('  %s - %s - %s: p_adj=%.4f, OR=%.2f, %s\n', ...
               sig_bh.Area{i}, ...
               sig_bh.Compartment{i}, ...
               sig_bh.VGAT_Subtype{i}, ...
                sig_bh.P_Value_BH(i), ...
                sig_bh.Odds_Ratio(i), ...
               sig_bh.Enrichment{i});
     end
 else
     fprintf('  None\n');
end

%% Save results
output_filename = sprintf('fisher_exact_results_%s_colocalization_byArea.csv', alpha);
writetable(results_table, output_filename);
fprintf('\n\nResults saved to: %s\n', output_filename);

%% Print detailed contingency tables by area
fprintf('\n\n====================================\n');
fprintf('DETAILED CONTINGENCY TABLES BY AREA\n');
fprintf('====================================\n\n');

for area_idx = 1:n_areas
    area_name = unique_areas{area_idx};
    area_data = data(strcmpi(data.Area, area_name), :);
    
    if isempty(area_data)
        continue;
    end
    
    fprintf('\n*** AREA: %s ***\n\n', area_name);
    
    for comp_idx = 1:3
        comp_label = compartment_labels{comp_idx};
        comp_name = compartments{comp_idx};
        area_comp_data = area_data(strcmpi(area_data.Compartment, comp_label), :);
        
        if isempty(area_comp_data)
            continue;
        end
        
        fprintf('=== %s ===\n\n', comp_name);
        
        % Calculate totals
        total_vgat_only = sum(area_comp_data.totalVGATonly, 'omitnan');
        total_cb_vgat = sum(area_comp_data.totalCBVGAT, 'omitnan');
        total_pv_vgat = sum(area_comp_data.totalPVVGAT, 'omitnan');
        total_cbpv_vgat = sum(area_comp_data.totalCBPVVGAT, 'omitnan');
        
        total_alpha_vgat_only = sum(area_comp_data.(['total' alpha 'VGATonly']), 'omitnan');
        total_alpha_cb_vgat = sum(area_comp_data.(['total' alpha 'CBVGAT']), 'omitnan');
        total_alpha_pv_vgat = sum(area_comp_data.(['total' alpha 'PVVGAT']), 'omitnan');
        total_alpha_cbpv_vgat = sum(area_comp_data.(['total' alpha 'CBPVVGAT']), 'omitnan');
        
        total_vgat_subtypes = [total_vgat_only, total_cb_vgat, total_pv_vgat, total_cbpv_vgat];
        total_alpha_subtypes = [total_alpha_vgat_only, total_alpha_cb_vgat, ...
                                 total_alpha_pv_vgat, total_alpha_cbpv_vgat];
        
        total_vgat_all = sum(total_vgat_subtypes);
        total_alpha_vgat_all = sum(total_alpha_subtypes);
        
        fprintf('%-20s | %-12s | %-12s | %-12s\n', 'VGAT Subtype', ...
                [alpha '+ Count'], [alpha '- Count'], 'Total');
        fprintf('%s\n', repmat('-', 1, 70));
        
        for subtype_idx = 1:4
            alpha_pos = total_alpha_subtypes(subtype_idx);
            total_subtype = total_vgat_subtypes(subtype_idx);
            alpha_neg = total_subtype - alpha_pos;
            
            fprintf('%-20s | %12d | %12d | %12d\n', ...
                    vgat_subtypes{subtype_idx}, alpha_pos, alpha_neg, total_subtype);
        end
        
        fprintf('%s\n', repmat('-', 1, 70));
        fprintf('%-20s | %12d | %12d | %12d\n\n', 'Total', ...
                total_alpha_vgat_all, total_vgat_all - total_alpha_vgat_all, total_vgat_all);
    end
end

%% Create visualization - Aggregated across areas (original plot)
figure('Position', [100, 100, 1200, 800]);

for comp_idx = 1:3
    subplot(1, 3, comp_idx);
    
    comp_name = compartments{comp_idx};
    
    % Aggregate data across all areas for this compartment
    comp_data = data(strcmpi(data.Compartment, compartment_labels{comp_idx}), :);
    
    if isempty(comp_data)
        continue;
    end
    
    % Calculate totals aggregated across areas
    total_vgat_only = sum(comp_data.totalVGATonly, 'omitnan');
    total_cb_vgat = sum(comp_data.totalCBVGAT, 'omitnan');
    total_pv_vgat = sum(comp_data.totalPVVGAT, 'omitnan');
    total_cbpv_vgat = sum(comp_data.totalCBPVVGAT, 'omitnan');
    
    total_alpha_vgat_only = sum(comp_data.(['total' alpha 'VGATonly']), 'omitnan');
    total_alpha_cb_vgat = sum(comp_data.(['total' alpha 'CBVGAT']), 'omitnan');
    total_alpha_pv_vgat = sum(comp_data.(['total' alpha 'PVVGAT']), 'omitnan');
    total_alpha_cbpv_vgat = sum(comp_data.(['total' alpha 'CBPVVGAT']), 'omitnan');
    
    total_vgat_subtypes = [total_vgat_only, total_cb_vgat, total_pv_vgat, total_cbpv_vgat];
    total_alpha_subtypes = [total_alpha_vgat_only, total_alpha_cb_vgat, ...
                             total_alpha_pv_vgat, total_alpha_cbpv_vgat];
    
    total_vgat_all = sum(total_vgat_subtypes);
    total_alpha_vgat_all = sum(total_alpha_subtypes);
    
    % Calculate Fisher's exact test for each subtype
    or_values = zeros(4, 1);
    ci_lower = zeros(4, 1);
    ci_upper = zeros(4, 1);
    p_values = zeros(4, 1);
    
    for subtype_idx = 1:4
        a = total_alpha_subtypes(subtype_idx);
        b = total_alpha_vgat_all - a;
        c = total_vgat_subtypes(subtype_idx) - a;
        d = (total_vgat_all - total_alpha_vgat_all) - c;
        
        contingency_table = [a, b; c, d];
        [~, p_values(subtype_idx), stats] = fishertest(contingency_table);
        or_values(subtype_idx) = stats.OddsRatio;
        ci_lower(subtype_idx) = stats.ConfidenceInterval(1);
        ci_upper(subtype_idx) = stats.ConfidenceInterval(2);
    end
    
    % Plot odds ratios
    y_pos = 1:4;
    
    hold on;
    
    % Plot reference line at OR = 1
    plot([1, 1], [0.5, 4.5], 'k--', 'LineWidth', 1.5);
    
    % Plot each odds ratio
    for i = 1:4
        % Color based on significance and direction
        if p_values(i) < 0.05
            if or_values(i) > 1
                color = [0.8, 0.2, 0.2]; % Red for significant enrichment
                marker = 'o';
            else
                color = [0.2, 0.2, 0.8]; % Blue for significant depletion
                marker = 'o';
            end
            marker_size = 10;
        else
            color = [0.5, 0.5, 0.5]; % Gray for non-significant
            marker = 'o';
            marker_size = 8;
        end
        
        % Plot confidence interval
        plot([ci_lower(i), ci_upper(i)], [y_pos(i), y_pos(i)], ...
             '-', 'Color', color, 'LineWidth', 2);
        
        % Plot odds ratio point
        plot(or_values(i), y_pos(i), marker, 'MarkerSize', marker_size, ...
             'MarkerFaceColor', color, 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
    end
    
    hold off;
    
    % Format plot
    set(gca, 'YTick', y_pos, 'YTickLabel', vgat_subtypes);
    xlabel('Odds Ratio');
    ylabel('VGAT Subtype');
    title(sprintf('%s\n%s Colocalization (All Areas)', comp_name, alpha_full));
    xlim([0, max([ci_upper; 3])]);
    ylim([0.5, 4.5]);
    grid on;
    set(gca, 'FontSize', 10);
end

sgtitle(sprintf('%s+VGAT+ Colocalization (Aggregated): Fisher Exact Test Results', alpha_full), ...
        'FontSize', 14, 'FontWeight', 'bold');

% Save figure
fig_filename = sprintf('fisher_exact_odds_ratios_%s_aggregated.png', alpha);
saveas(gcf, fig_filename);
fprintf('Figure saved to: %s\n', fig_filename);

fig_filename_svg = sprintf('fisher_exact_odds_ratios_%s_aggregated.svg', alpha);
saveas(gcf, fig_filename_svg, 'svg');
fprintf('Figure saved to: %s\n', fig_filename_svg);

%% Create visualization by Area and Compartment (matches exported table)
figure('Position', [100, 100, 1400, 300*n_areas]);

subplot_idx = 1;
for area_idx = 1:n_areas
    area_name = unique_areas{area_idx};
    
    for comp_idx = 1:3
        subplot(n_areas, 3, subplot_idx);
        
        comp_label = compartment_labels{comp_idx};
        comp_name = compartments{comp_idx};
        
        % Get results from the results_table that match this area and compartment
        area_comp_results = results_table(strcmp(results_table.Area, area_name) & ...
                                          strcmp(results_table.Compartment, comp_name), :);
        
        if isempty(area_comp_results)
            title(sprintf('%s - %s\n(No data)', area_name, comp_name));
            subplot_idx = subplot_idx + 1;
            continue;
        end
        
        % Extract values from results table
        or_values = area_comp_results.Odds_Ratio;
        ci_lower = area_comp_results.CI_Lower;
        ci_upper = area_comp_results.CI_Upper;
        p_values = area_comp_results.P_Value;
        
        % Plot odds ratios
        y_pos = 1:4;
        
        hold on;
        
        % Plot reference line at OR = 1
        plot([1, 1], [0.5, 4.5], 'k--', 'LineWidth', 1.5);
        
        % Plot each odds ratio
        for i = 1:4
            % Color based on significance and direction
            if p_values(i) < 0.05
                if or_values(i) > 1
                    color = [0.8, 0.2, 0.2]; % Red for significant enrichment
                else
                    color = [0.2, 0.2, 0.8]; % Blue for significant depletion
                end
                marker_size = 10;
            else
                color = [0.5, 0.5, 0.5]; % Gray for non-significant
                marker_size = 8;
            end
            
            % Plot confidence interval
            plot([ci_lower(i), ci_upper(i)], [y_pos(i), y_pos(i)], ...
                 '-', 'Color', color, 'LineWidth', 2);
            
            % Plot odds ratio point
            plot(or_values(i), y_pos(i), 'o', 'MarkerSize', marker_size, ...
                 'MarkerFaceColor', color, 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
        end
        
        hold off;
        
        % Format plot
        set(gca, 'YTick', y_pos, 'YTickLabel', vgat_subtypes);
        xlabel('Odds Ratio');
        if comp_idx == 1
            ylabel('VGAT Subtype');
        end
        title(sprintf('%s - %s', area_name, comp_name));
        xlim([0, max([ci_upper; 3])]);
        ylim([0.5, 4.5]);
        grid on;
        set(gca, 'FontSize', 9);
        
        subplot_idx = subplot_idx + 1;
    end
end

sgtitle(sprintf('%s+VGAT+ Colocalization by Area: Fisher Exact Test Results', alpha_full), ...
        'FontSize', 14, 'FontWeight', 'bold');

% Save figure
fig_filename_area_png = sprintf('fisher_exact_odds_ratios_%s_by_area.png', alpha);
saveas(gcf, fig_filename_area_png);
fprintf('Figure saved to: %s\n', fig_filename_area_png);

fig_filename_area_svg = sprintf('fisher_exact_odds_ratios_%s_by_area.svg', alpha);
saveas(gcf, fig_filename_area_svg, 'svg');
fprintf('Figure saved to: %s\n', fig_filename_area_svg);

%% Helper function for significance stars
function stars = get_significance_stars(p)
    if p < 0.001
        stars = '***';
    elseif p < 0.01
        stars = '**';
    elseif p < 0.05
        stars = '*';
    else
        stars = '';
    end
end