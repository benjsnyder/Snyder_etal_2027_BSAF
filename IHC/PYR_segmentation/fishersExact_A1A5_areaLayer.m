%% VGAT Subtype Colocalization Analysis by Area and Layer using Fisher's Exact Test
% This script tests for preferential colocalization between alpha1/alpha5
% and specific VGAT+ subtypes across different brain areas and cortical layers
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
fprintf('Analyzing %s colocalization data by Area and Layer...\n\n', alpha_full);

%% Check what areas and layers are available
if ~any(strcmp(data.Properties.VariableNames, 'Area'))
    error('Area column not found in data!');
end
if ~any(strcmp(data.Properties.VariableNames, 'Layer'))
    error('Layer column not found in data!');
end

% Get unique areas and layers
unique_areas = unique(data.Area);
unique_layers = unique(data.Layer);

fprintf('Available Areas: %s\n', strjoin(unique_areas, ', '));
fprintf('Available Layers: %s\n\n', strjoin(unique_layers, ', '));

%% Define VGAT subtypes
vgat_subtypes = {'VGAT Only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
vgat_column_suffixes = {'VGATonly', 'CBVGAT', 'PVVGAT', 'CBPVVGAT'};

%% Initialize results storage
results_table = table();
result_idx = 1;

%% Perform Fisher's Exact Test for each area-layer combination and subtype
fprintf('====================================\n');
fprintf('FISHER EXACT TEST RESULTS\n');
fprintf('====================================\n\n');

for area_idx = 1:length(unique_areas)
    current_area = unique_areas{area_idx};
    
    fprintf('========================================\n');
    fprintf('AREA: %s\n', current_area);
    fprintf('========================================\n\n');
    
    for layer_idx = 1:length(unique_layers)
        current_layer = unique_layers{layer_idx};
        
        % Filter rows for this area-layer combination (across all compartments)
        area_layer_data = data(strcmp(data.Area, current_area) & ...
                               strcmp(data.Layer, current_layer), :);
        
        if isempty(area_layer_data)
            fprintf('  %s: No data\n\n', current_layer);
            continue;
        end
        
        fprintf('=== %s - %s ===\n', current_area, current_layer);
        fprintf('Number of observations: %d\n', height(area_layer_data));
        
        % Calculate totals for this area-layer combination across all cells and compartments
        % Total VGAT puncta of each subtype
        total_vgat_only = sum(area_layer_data.totalVGATonly, 'omitnan');
        total_cb_vgat = sum(area_layer_data.totalCBVGAT, 'omitnan');
        total_pv_vgat = sum(area_layer_data.totalPVVGAT, 'omitnan');
        total_cbpv_vgat = sum(area_layer_data.totalCBPVVGAT, 'omitnan');
        
        % Total alpha+ puncta of each VGAT subtype
        total_alpha_vgat_only = sum(area_layer_data.(['total' alpha 'VGATonly']), 'omitnan');
        total_alpha_cb_vgat = sum(area_layer_data.(['total' alpha 'CBVGAT']), 'omitnan');
        total_alpha_pv_vgat = sum(area_layer_data.(['total' alpha 'PVVGAT']), 'omitnan');
        total_alpha_cbpv_vgat = sum(area_layer_data.(['total' alpha 'CBPVVGAT']), 'omitnan');
        
        % Store in arrays for easier processing
        total_vgat_subtypes = [total_vgat_only, total_cb_vgat, total_pv_vgat, total_cbpv_vgat];
        total_alpha_subtypes = [total_alpha_vgat_only, total_alpha_cb_vgat, ...
                                 total_alpha_pv_vgat, total_alpha_cbpv_vgat];
        
        % Total VGAT and alpha+VGAT
        total_vgat_all = sum(total_vgat_subtypes);
        total_alpha_vgat_all = sum(total_alpha_subtypes);
        
        if total_vgat_all == 0
            fprintf('  No VGAT+ puncta found\n\n');
            continue;
        end
        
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
            
            % Skip if any cell is zero (can cause issues with OR calculation)
            if a == 0 || b == 0 || c == 0 || d == 0
                fprintf('  %s: Skipped (zero cell in contingency table)\n', subtype_name);
                
                % Still store the result but mark it
                results_table.Area{result_idx} = current_area;
                results_table.Layer{result_idx} = current_layer;
                results_table.VGAT_Subtype{result_idx} = subtype_name;
                results_table.alpha{result_idx} = alpha_full;
                results_table.n_alphaPos_ThisSubtype(result_idx) = a;
                results_table.n_alphaPos_OtherSubtypes(result_idx) = b;
                results_table.n_alphaNeg_ThisSubtype(result_idx) = c;
                results_table.n_alphaNeg_OtherSubtypes(result_idx) = d;
                results_table.Total_ThisSubtype(result_idx) = a + c;
                results_table.Total_alphaPos(result_idx) = a + b;
                results_table.P_Value(result_idx) = NaN;
                results_table.Odds_Ratio(result_idx) = NaN;
                results_table.CI_Lower(result_idx) = NaN;
                results_table.CI_Upper(result_idx) = NaN;
                results_table.Enrichment{result_idx} = 'Cannot test';
                results_table.Prop_In_alphaPos(result_idx) = NaN;
                results_table.Prop_Expected(result_idx) = total_vgat_subtypes(subtype_idx) / total_vgat_all;
                results_table.alphaPos_Rate_ThisSubtype(result_idx) = NaN;
                
                result_idx = result_idx + 1;
                continue;
            end
            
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
            results_table.Area{result_idx} = current_area;
            results_table.Layer{result_idx} = current_layer;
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
% Total number of tests = 3 compartments × 4 subtypes = 12 tests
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
fprintf('====================================\n');
fprintf('SUMMARY OF SIGNIFICANT FINDINGS\n');
fprintf('====================================\n\n');

fprintf('Uncorrected (p < 0.05):\n');
sig_uncorrected = results_table(results_table.Significant_Uncorrected, :);
if height(sig_uncorrected) > 0
    for i = 1:height(sig_uncorrected)
        fprintf('  %s - %s: p=%.4f, OR=%.2f, %s\n', ...
                sig_uncorrected.Layer{i}, ...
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
         fprintf('  %s - %s: p_adj=%.4f, OR=%.2f, %s\n', ...
               sig_bh.Layer{i}, ...
               sig_bh.VGAT_Subtype{i}, ...
               sig_bh.P_Value_BH(i), ...
               sig_bh.Odds_Ratio(i), ...
               sig_bh.Enrichment{i});
     end
 else
     fprintf('  None\n');
end
%% Save results
output_filename = sprintf('fisher_exact_results_AreaLayer_%s_colocalization.csv', alpha);
writetable(results_table, output_filename);
fprintf('\n\nResults saved to: %s\n', output_filename);

%% Print detailed contingency tables
fprintf('\n\n====================================\n');
fprintf('DETAILED CONTINGENCY TABLES\n');
fprintf('====================================\n\n');

for area_idx = 1:length(unique_areas)
    current_area = unique_areas{area_idx};
    
    fprintf('========================================\n');
    fprintf('AREA: %s\n', current_area);
    fprintf('========================================\n\n');
    
    for layer_idx = 1:length(unique_layers)
        current_layer = unique_layers{layer_idx};
        
        area_layer_data = data(strcmp(data.Area, current_area) & ...
                               strcmp(data.Layer, current_layer), :);
        
        if isempty(area_layer_data)
            continue;
        end
        
        fprintf('=== %s - %s ===\n\n', current_area, current_layer);
        
        % Calculate totals
        total_vgat_only = sum(area_layer_data.totalVGATonly, 'omitnan');
        total_cb_vgat = sum(area_layer_data.totalCBVGAT, 'omitnan');
        total_pv_vgat = sum(area_layer_data.totalPVVGAT, 'omitnan');
        total_cbpv_vgat = sum(area_layer_data.totalCBPVVGAT, 'omitnan');
        
        total_alpha_vgat_only = sum(area_layer_data.(['total' alpha 'VGATonly']), 'omitnan');
        total_alpha_cb_vgat = sum(area_layer_data.(['total' alpha 'CBVGAT']), 'omitnan');
        total_alpha_pv_vgat = sum(area_layer_data.(['total' alpha 'PVVGAT']), 'omitnan');
        total_alpha_cbpv_vgat = sum(area_layer_data.(['total' alpha 'CBPVVGAT']), 'omitnan');
        
        total_vgat_subtypes = [total_vgat_only, total_cb_vgat, total_pv_vgat, total_cbpv_vgat];
        total_alpha_subtypes = [total_alpha_vgat_only, total_alpha_cb_vgat, ...
                                 total_alpha_pv_vgat, total_alpha_cbpv_vgat];
        
        total_vgat_all = sum(total_vgat_subtypes);
        total_alpha_vgat_all = sum(total_alpha_subtypes);
        
        if total_vgat_all == 0
            fprintf('  No data\n\n');
            continue;
        end
        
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

%% Create visualization - Odds Ratios with confidence intervals
% Create one figure per area
for area_idx = 1:length(unique_areas)
    current_area = unique_areas{area_idx};
    
    % Get all layers for this area that have data
    area_results = results_table(strcmp(results_table.Area, current_area) & ...
                                 ~isnan(results_table.P_Value), :);
    
    if isempty(area_results)
        continue;
    end
    
    layers_in_area = unique(area_results.Layer);
    n_layers = length(layers_in_area);
    
    if n_layers == 0
        continue;
    end
    
    % Create figure with appropriate size
    fig_width = min(1600, 400 * n_layers);
    figure('Position', [100, 100, fig_width, 800]);
    
    for layer_idx = 1:n_layers
        current_layer = layers_in_area{layer_idx};
        
        subplot(1, n_layers, layer_idx);
        
        % Get data for this area-layer combination
        layer_results = area_results(strcmp(area_results.Layer, current_layer), :);
        
        if isempty(layer_results)
            continue;
        end
        
        % Prepare data for plotting
        y_pos = 1:4;
        or_values = layer_results.Odds_Ratio;
        ci_lower = layer_results.CI_Lower;
        ci_upper = layer_results.CI_Upper;
        p_values = layer_results.P_Value;
        
        % Plot odds ratios with confidence intervals
        hold on;
        
        % Plot reference line at OR = 1
        plot([1, 1], [0.5, 4.5], 'k--', 'LineWidth', 1.5);
        
        % Plot each odds ratio
        for i = 1:4
            % Color based on significance and direction
            if p_values(i) < 0.05
                if or_values(i) > 1
                    color = [0.8, 0.2, 0.2]; % Red for significant enrichment
                    marker_type = 'o';
                else
                    color = [0.2, 0.2, 0.8]; % Blue for significant depletion
                    marker_type = 'o';
                end
                marker_size = 10;
            else
                color = [0.5, 0.5, 0.5]; % Gray for non-significant
                marker_type = 'o';
                marker_size = 8;
            end
            
            % Plot confidence interval
            plot([ci_lower(i), ci_upper(i)], [y_pos(i), y_pos(i)], ...
                 '-', 'Color', color, 'LineWidth', 2);
            
            % Plot odds ratio point
            plot(or_values(i), y_pos(i), marker_type, 'markerSize', marker_size, ...
                 'markerFaceColor', color, 'markerEdgeColor', 'k', 'LineWidth', 1.5);
        end
        
        hold off;
        
        % Format plot
        set(gca, 'YTick', y_pos, 'YTickLabel', vgat_subtypes);
        xlabel('Odds Ratio');
        if layer_idx == 1
            ylabel('VGAT Subtype');
        end
        title(sprintf('%s\n%s Colocalization', current_layer, alpha_full));
        xlim([0, max([ci_upper; 3])]);
        ylim([0.5, 4.5]);
        grid on;
        set(gca, 'FontSize', 10);
        
        % % Add legend on last subplot
        % if layer_idx == n_layers
        %     legend({'OR = 1 (no preference)', 'Significant', 'Non-significant'}, ...
        %            'Location', 'best');
        % end
    end
    
    sgtitle(sprintf('%s: %s+VGAT+ Colocalization by Layer', ...
                    current_area, alpha_full), ...
            'FontSize', 14, 'FontWeight', 'bold');
    
    % Save figure
    fig_filename = sprintf('fisher_exact_odds_ratios_%s_%s.png', ...
                          current_area, alpha);
    saveas(gcf, fig_filename);
    fprintf('Figure saved to: %s\n', fig_filename);

    % Save figure svg
    fig_filename = sprintf('fisher_exact_odds_ratios_%s_%s.svg', ...
                          current_area, alpha);
    saveas(gcf, fig_filename);
    fprintf('Figure saved to: %s\n', fig_filename);
end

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