%% ========================================================================
%% VGAT COLOCALIZATION PIE CHARTS BY AREA AND LAYER
%% ========================================================================
clc; clear; close all;

%% Load data
% % For A1 analysis
% data = readtable('countsProportions_allData_withA1overlap.csv');

% For A5 analysis
data = readtable('countsProportions_allData_withA5overlap.csv');

VarNames = data.Properties.VariableNames;

%% Determine which marker we're analyzing (A1 or A5)
if any(contains(VarNames, 'A5'))
    marker = 'A5';
    marker_full = 'Alpha5';
else
    marker = 'A1';
    marker_full = 'Alpha1';
end

fprintf('========================================\n');
fprintf('=== LAYER-BASED ANALYSIS ===\n');
fprintf('Analyzing %s colocalization data by layer...\n', marker_full);
fprintf('========================================\n');

%% Define layers and VGAT subtypes
% Get unique layers from data (string/categorical)
unique_layers = unique(data.Layer);
unique_layers = unique_layers(~cellfun(@isempty, unique_layers)); % Remove empty entries

% Convert to cell array of strings if needed
if ~iscell(unique_layers)
    unique_layers = cellstr(unique_layers);
end

n_layers = length(unique_layers);

fprintf('Found %d unique layers: ', n_layers);
fprintf('%s ', unique_layers{:});
fprintf('\n\n');

vgat_subtypes = {'VGAT Only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};

%% Define colors for layers
% Colors for Supra (superficial) and Infra (deep) layers
% Define specific colors - adjust order based on your data
colors_layers = [
    0.9 0.5 0.2;   % Orange/Yellow for Supra (superficial)
    0.2 0.4 0.8;   % Blue for Infra (deep)
];

% If you have more than 2 layers or different names, use this instead:
if n_layers > 2
    colors_layers = jet(n_layers);
end

colors_subtypes = [0.7 0.7 0.7;   % VGAT only - Gray
                   0.3 0.6 0.8;   % CB+VGAT+ - Light Blue
                   0.8 0.3 0.5;   % PV+VGAT+ - Pink
                   0.6 0.2 0.7];  % CB+PV+VGAT+ - Purple

%% Create output directory
output_dir = './figures/layer_analysis';
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% Get unique areas
unique_areas = unique(data.Area);
unique_areas = unique_areas(~cellfun(@isempty, unique_areas));

fprintf('Found %d unique brain areas\n', length(unique_areas));
fprintf('========================================\n\n');

%% ========================================================================
%% GENERATE LAYER-SPECIFIC PIE CHARTS FOR EACH AREA
%% ========================================================================

for area_idx = 1:length(unique_areas)
    current_area = unique_areas{area_idx};
    fprintf('Processing area: %s\n', current_area);
    
    % Filter data for current area
    area_data = data(strcmp(data.Area, current_area), :);
    
    % Initialize arrays for this area
    area_layer_counts = zeros(1, n_layers);
    area_layer_subtype_counts = zeros(n_layers, 4);
    
    % Aggregate by layer for this area
    for layer_idx = 1:n_layers
        current_layer = unique_layers{layer_idx};
        
        % Filter rows for this layer within current area
        % Handle both cell and string comparisons
        if iscell(area_data.Layer)
            layer_area_data = area_data(strcmp(area_data.Layer, current_layer), :);
        else
            layer_area_data = area_data(strcmp(cellstr(area_data.Layer), current_layer), :);
        end
        
        if isempty(layer_area_data)
            continue;
        end
        
        % Total VGAT+ puncta colocalizing with marker in this layer
        area_layer_counts(layer_idx) = sum(layer_area_data.(['total' marker 'VGAT']), 'omitnan');
        
        % Subtype breakdown for this layer
        area_layer_subtype_counts(layer_idx, 1) = sum(layer_area_data.(['total' marker 'VGATonly']), 'omitnan');
        area_layer_subtype_counts(layer_idx, 2) = sum(layer_area_data.(['total' marker 'CBVGAT']), 'omitnan');
        area_layer_subtype_counts(layer_idx, 3) = sum(layer_area_data.(['total' marker 'PVVGAT']), 'omitnan');
        area_layer_subtype_counts(layer_idx, 4) = sum(layer_area_data.(['total' marker 'CBPVVGAT']), 'omitnan');
    end
    
    % Check if this area has data
    if sum(area_layer_counts) == 0
        fprintf('  Warning: No colocalization data for area %s, skipping...\n', current_area);
        continue;
    end
    
    %% Determine subplot layout based on number of layers
    % Create layout: 1 main pie + N layer subtype pies
    if n_layers <= 2
        n_rows = 1;
        n_cols = 3;  % Main pie + 2 layer pies
    elseif n_layers <= 3
        n_rows = 2;
        n_cols = 2;
    elseif n_layers <= 5
        n_rows = 2;
        n_cols = 3;
    else
        n_rows = 3;
        n_cols = 3;
    end
    
    % Create figure for this area
    fig_height = 400 * n_rows;
    fig_width = 450 * n_cols;
    figure('Position', [50 + area_idx*30, 50 + area_idx*30, fig_width, fig_height]);
    set(gcf, 'Color', 'w');
    
    %% Main pie chart - VGAT+ puncta by layer for this area
    subplot(n_rows, n_cols, 1)
    
    % Filter out layers with no data for cleaner main pie
    non_zero_layers = area_layer_counts > 0;
    if sum(non_zero_layers) > 0
        p = pie(area_layer_counts(non_zero_layers));
        
        % Get indices for non-zero layers
        layer_indices = find(non_zero_layers);
        
        % Customize colors and appearance
        for i = 1:2:length(p)
            color_idx = (i+1)/2;
            actual_layer_idx = layer_indices(color_idx);
            p(i).FaceColor = colors_layers(actual_layer_idx, :);
            p(i).EdgeColor = 'w';
            p(i).LineWidth = 2;
        end
        
        % Add labels with percentages and counts
        for i = 2:2:length(p)
            label_idx = (i)/2;
            actual_layer_idx = layer_indices(label_idx);
            actual_layer = unique_layers{actual_layer_idx};
            pct = 100 * area_layer_counts(actual_layer_idx) / sum(area_layer_counts);
            p(i).String = sprintf('%s\n%.1f%%\n(n=%d)', ...
                actual_layer, pct, area_layer_counts(actual_layer_idx));
            p(i).FontSize = 11;
            p(i).FontWeight = 'bold';
        end
        
        title(sprintf('Area %s\nLayer Distribution', current_area), ...
              'FontSize', 13, 'FontWeight', 'bold');
    else
        text(0.5, 0.5, 'No Data', 'HorizontalAlignment', 'center', ...
             'FontSize', 14, 'Color', [0.5 0.5 0.5]);
        axis off;
    end
    
    %% Create subtype pie charts for each layer
    for layer_idx = 1:n_layers
        subplot(n_rows, n_cols, 1 + layer_idx)
        
        % Get counts for this layer
        counts = area_layer_subtype_counts(layer_idx, :);
        total_count = sum(counts);
        
        % Only create pie if there are counts
        if total_count > 0
            % Filter out zero values for cleaner pie chart
            non_zero_idx = counts > 0;
            counts_filtered = counts(non_zero_idx);
            subtypes_filtered = vgat_subtypes(non_zero_idx);
            colors_filtered = colors_subtypes(non_zero_idx, :);
            
            p = pie(counts_filtered);
            
            % Customize colors
            for i = 1:2:length(p)
                color_idx = (i+1)/2;
                p(i).FaceColor = colors_filtered(color_idx, :);
                p(i).EdgeColor = 'w';
                p(i).LineWidth = 1.5;
            end
            
            % Add labels
            label_counter = 1;
            for i = 2:2:length(p)
                pct = 100 * counts_filtered(label_counter) / total_count;
                p(i).String = sprintf('%s\n%.1f%%\n(n=%d)', ...
                    subtypes_filtered{label_counter}, pct, counts_filtered(label_counter));
                p(i).FontSize = 9;
                label_counter = label_counter + 1;
            end
            
            title(sprintf('%s Layer\nSubtype Breakdown (n=%d)', ...
                  unique_layers{layer_idx}, total_count), ...
                  'FontSize', 11, 'FontWeight', 'bold');
        else
            % No data for this layer
            text(0.5, 0.5, 'No Data', 'HorizontalAlignment', 'center', ...
                 'FontSize', 12, 'Color', [0.5 0.5 0.5]);
            axis off;
            title(sprintf('%s Layer\nSubtype Breakdown', unique_layers{layer_idx}), ...
                  'FontSize', 11, 'FontWeight', 'bold');
        end
    end
    
    %% Add overall figure title
    sgtitle(sprintf('Area %s: VGAT+ %s Colocalization by Layer', ...
            current_area, marker_full), 'FontSize', 16, 'FontWeight', 'bold');
    
    %% Save area-specific figure
    clean_area_name = regexprep(current_area, '[^\w]', '_');
    
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_Layer_PieCharts.png', marker, clean_area_name)), 'png');
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_Layer_PieCharts.svg', marker, clean_area_name)), 'svg');
    exportgraphics(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_Layer_PieCharts.eps', marker, clean_area_name)), ...
                   "Resolution", 300, "ContentType", "vector");
    

    %% Create subtype stacked bar charts for each layer
    figure;
    
    % Prepare data for stacked bar chart - convert to percentages
    bar_data = zeros(n_layers, length(vgat_subtypes));
    layer_totals = zeros(n_layers, 1);
    
    for layer_idx = 1:n_layers
        total_count = sum(area_layer_subtype_counts(layer_idx, :));
        layer_totals(layer_idx) = total_count;
        if total_count > 0
            bar_data(layer_idx, :) = 100 * area_layer_subtype_counts(layer_idx, :) / total_count;
        end
    end
    
    % Create the stacked bar chart
    h = bar(bar_data, 'stacked');
    
    % Customize colors for each subtype
    for i = 1:length(vgat_subtypes)
        h(i).FaceColor = colors_subtypes(i, :);
        h(i).EdgeColor = 'w';
        h(i).LineWidth = 1.5;
    end
    
    % Customize axes
    set(gca, 'XTickLabel', unique_layers);
    xlabel('Layer', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('Percentage of VGAT Puncta (%)', 'FontSize', 11, 'FontWeight', 'bold');
    title(sprintf('%s - %s VGAT Subtype Distribution by Layer', clean_area_name, marker), 'FontSize', 12, 'FontWeight', 'bold');
    ylim([0 100]);  % Set y-axis from 0 to 100%
    
    % Create legend
    legend(vgat_subtypes, 'Location', 'bestoutside', 'FontSize', 9);
    
    % Add percentage labels and counts on bars
    for layer_idx = 1:n_layers
        total_count = layer_totals(layer_idx);
        if total_count > 0
            cumulative = 0;
            for subtype_idx = 1:length(vgat_subtypes)
                count = area_layer_subtype_counts(layer_idx, subtype_idx);
                if count > 0
                    pct = 100 * count / total_count;
                    y_pos = cumulative + pct/2;
                    % Only show label if percentage is substantial enough
                    if pct >= 5  % Show label if >= 5%
                        text(layer_idx, y_pos, sprintf('%.1f%%\n(n=%d)', pct, count), ...
                            'HorizontalAlignment', 'center', ...
                            'VerticalAlignment', 'middle', ...
                            'FontSize', 8, 'FontWeight', 'bold', ...
                            'Color', 'w');
                    end
                    cumulative = cumulative + pct;
                end
            end
        end
    end
    
    grid on
    grid minor
    set(gca, 'FontSize', 10);
    
    % Optional: Add total counts below each bar
    xticks_pos = 1:n_layers;
    for layer_idx = 1:n_layers
        text(layer_idx, -5, sprintf('n=%d', layer_totals(layer_idx)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', ...
            'FontSize', 9, 'FontWeight', 'bold');
    end

    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_Layer_stackedBar.png', marker, clean_area_name)), 'png');
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_Layer_stackedBar.svg', marker, clean_area_name)), 'svg');
    exportgraphics(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_Layer_stackedBar.eps', marker, clean_area_name)), ...
                   "Resolution", 300, "ContentType", "vector");

    fprintf('  Saved layer-based figures for area %s\n', current_area);
    


    %% Create area-specific layer summary table
    area_layer_summary = table();
    for i = 1:n_layers
        for j = 1:4
            row = table();
            row.Area = {current_area};
            row.Layer = unique_layers(i);
            row.Subtype = vgat_subtypes(j);
            row.Count = area_layer_subtype_counts(i, j);
            if sum(area_layer_subtype_counts(i, :)) > 0
                row.PercentOfLayer = 100 * area_layer_subtype_counts(i, j) / sum(area_layer_subtype_counts(i, :));
            else
                row.PercentOfLayer = 0;
            end
            row.PercentOfAreaTotal = 100 * area_layer_subtype_counts(i, j) / sum(area_layer_counts);
            area_layer_summary = [area_layer_summary; row];
        end
    end
    
    % Save area-specific layer summary
    writetable(area_layer_summary, fullfile(output_dir, ...
               sprintf('VGAT_%s_Area_%s_Layer_Summary.csv', marker, clean_area_name)));
    
    fprintf('  Saved summary table for area %s\n\n', current_area);
end

%% ========================================================================
%% CREATE COMPREHENSIVE LAYER COMPARISON ACROSS ALL AREAS
%% ========================================================================
fprintf('========================================\n');
fprintf('=== CREATING COMPREHENSIVE LAYER COMPARISON ===\n');
fprintf('========================================\n');

% Prepare data for all areas and layers
n_areas = length(unique_areas);
all_layer_counts = zeros(n_areas, n_layers);
all_layer_subtype_counts = zeros(n_areas, n_layers, 4); % areas x layers x subtypes

for area_idx = 1:n_areas
    current_area = unique_areas{area_idx};
    area_data = data(strcmp(data.Area, current_area), :);
    
    for layer_idx = 1:n_layers
        current_layer = unique_layers{layer_idx};
        
        % Filter for this layer
        if iscell(area_data.Layer)
            layer_area_data = area_data(strcmp(area_data.Layer, current_layer), :);
        else
            layer_area_data = area_data(strcmp(cellstr(area_data.Layer), current_layer), :);
        end
        
        if ~isempty(layer_area_data)
            all_layer_counts(area_idx, layer_idx) = sum(layer_area_data.(['total' marker 'VGAT']), 'omitnan');
            all_layer_subtype_counts(area_idx, layer_idx, 1) = sum(layer_area_data.(['total' marker 'VGATonly']), 'omitnan');
            all_layer_subtype_counts(area_idx, layer_idx, 2) = sum(layer_area_data.(['total' marker 'CBVGAT']), 'omitnan');
            all_layer_subtype_counts(area_idx, layer_idx, 3) = sum(layer_area_data.(['total' marker 'PVVGAT']), 'omitnan');
            all_layer_subtype_counts(area_idx, layer_idx, 4) = sum(layer_area_data.(['total' marker 'CBPVVGAT']), 'omitnan');
        end
    end
end

%% Create comprehensive comparison figure
figure('Position', [100, 100, 1600, 1000]);
set(gcf, 'Color', 'w');

%% Subplot 1: Grouped bar chart - Layer distribution by area
subplot(2, 2, 1)
b = bar(all_layer_counts, 'grouped');
for i = 1:n_layers
    b(i).FaceColor = colors_layers(i, :);
    b(i).EdgeColor = 'w';
    b(i).LineWidth = 1.5;
end
set(gca, 'XTickLabel', unique_areas, 'FontSize', 10);
ylabel('Number of VGAT+ Puncta', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Brain Area', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Layer Distribution by Area\n%s Colocalization', marker_full), ...
      'FontSize', 13, 'FontWeight', 'bold');
legend(unique_layers, 'Location', 'best', 'FontSize', 9);
grid on;
box off;

%% Subplot 2: Stacked bar - Subtype proportions by area
subplot(2, 2, 2)
area_subtype_proportions = zeros(n_areas, 4);
for area_idx = 1:n_areas
    total_for_area = sum(squeeze(all_layer_subtype_counts(area_idx, :, :)), 'all');
    if total_for_area > 0
        for subtype_idx = 1:4
            area_subtype_proportions(area_idx, subtype_idx) = ...
                sum(all_layer_subtype_counts(area_idx, :, subtype_idx)) / total_for_area * 100;
        end
    end
end

b = bar(area_subtype_proportions, 'stacked');
for i = 1:4
    b(i).FaceColor = colors_subtypes(i, :);
    b(i).EdgeColor = 'w';
    b(i).LineWidth = 1.5;
end
set(gca, 'XTickLabel', unique_areas, 'FontSize', 10);
ylabel('Percentage (%)', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Brain Area', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Subtype Distribution by Area\n%s Colocalization', marker_full), ...
      'FontSize', 13, 'FontWeight', 'bold');
legend(vgat_subtypes, 'Location', 'best', 'FontSize', 9);
grid on;
box off;
ylim([0 100]);

%% Subplot 3: Heatmap - Layer x Area counts
subplot(2, 2, 3)
imagesc(all_layer_counts');
colormap(hot);
c = colorbar;
c.Label.String = 'Number of VGAT+ Puncta';
c.Label.FontSize = 11;
c.Label.FontWeight = 'bold';
set(gca, 'XTick', 1:n_areas, 'XTickLabel', unique_areas, 'FontSize', 10);
set(gca, 'YTick', 1:n_layers, 'YTickLabel', unique_layers, 'FontSize', 10);
xlabel('Brain Area', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Cortical Layer', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Heatmap: VGAT+ %s by Area and Layer', marker_full), ...
      'FontSize', 13, 'FontWeight', 'bold');
axis xy;

% Add text annotations on heatmap
for i = 1:n_areas
    for j = 1:n_layers
        val = all_layer_counts(i, j);
        if val > 0
            text(i, j, sprintf('%d', val), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', ...
                'Color', 'w', 'FontSize', 9, 'FontWeight', 'bold');
        end
    end
end

%% Subplot 4: Layer-specific subtype distribution across areas
subplot(2, 2, 4)
% Calculate mean subtype proportions across all areas for each layer
layer_subtype_props = zeros(n_layers, 4);
for layer_idx = 1:n_layers
    total_layer = sum(all_layer_subtype_counts(:, layer_idx, :), 'all');
    if total_layer > 0
        for subtype_idx = 1:4
            layer_subtype_props(layer_idx, subtype_idx) = ...
                sum(all_layer_subtype_counts(:, layer_idx, subtype_idx)) / total_layer * 100;
        end
    end
end

b = bar(layer_subtype_props, 'stacked');
for i = 1:4
    b(i).FaceColor = colors_subtypes(i, :);
    b(i).EdgeColor = 'w';
    b(i).LineWidth = 1.5;
end
set(gca, 'XTickLabel', unique_layers, 'FontSize', 10);
ylabel('Percentage (%)', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Cortical Layer', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Subtype Distribution by Layer\n(Pooled Across Areas)', marker_full), ...
      'FontSize', 13, 'FontWeight', 'bold');
legend(vgat_subtypes, 'Location', 'best', 'FontSize', 9);
grid on;
box off;
ylim([0 100]);

sgtitle(sprintf('Comprehensive Layer Analysis: VGAT+ %s Colocalization', marker_full), ...
        'FontSize', 17, 'FontWeight', 'bold');

% Save comprehensive comparison
saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Comprehensive_Layer_Comparison.png', marker)), 'png');
saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Comprehensive_Layer_Comparison.svg', marker)), 'svg');
exportgraphics(gcf, fullfile(output_dir, sprintf('VGAT_%s_Comprehensive_Layer_Comparison.eps', marker)), ...
               "Resolution", 300, "ContentType", "vector");

fprintf('Comprehensive layer comparison figure saved!\n');

%% ========================================================================
%% SAVE COMPREHENSIVE SUMMARY TABLES
%% ========================================================================

% Table 1: All areas, all layers, all subtypes
comprehensive_layer_summary = table();
for area_idx = 1:n_areas
    current_area = unique_areas{area_idx};
    for layer_idx = 1:n_layers
        for subtype_idx = 1:4
            row = table();
            row.Area = {current_area};
            row.Layer = unique_layers(layer_idx);
            row.Subtype = vgat_subtypes(subtype_idx);
            row.Count = all_layer_subtype_counts(area_idx, layer_idx, subtype_idx);
            
            layer_total = sum(squeeze(all_layer_subtype_counts(area_idx, layer_idx, :)));
            if layer_total > 0
                row.PercentOfLayer = 100 * all_layer_subtype_counts(area_idx, layer_idx, subtype_idx) / layer_total;
            else
                row.PercentOfLayer = 0;
            end
            
            area_total = sum(all_layer_counts(area_idx, :));
            if area_total > 0
                row.PercentOfArea = 100 * all_layer_subtype_counts(area_idx, layer_idx, subtype_idx) / area_total;
            else
                row.PercentOfArea = 0;
            end
            
            comprehensive_layer_summary = [comprehensive_layer_summary; row];
        end
    end
end

writetable(comprehensive_layer_summary, fullfile(output_dir, ...
           sprintf('VGAT_%s_Comprehensive_Layer_AllAreas_Summary.csv', marker)));

fprintf('Comprehensive layer summary table saved!\n');

% Table 2: Layer totals by area
layer_totals_by_area = table();
for area_idx = 1:n_areas
    for layer_idx = 1:n_layers
        row = table();
        row.Area = unique_areas(area_idx);
        row.Layer = unique_layers(layer_idx);
        row.TotalVGAT = all_layer_counts(area_idx, layer_idx);
        row.VGATonly = all_layer_subtype_counts(area_idx, layer_idx, 1);
        row.CB_VGAT = all_layer_subtype_counts(area_idx, layer_idx, 2);
        row.PV_VGAT = all_layer_subtype_counts(area_idx, layer_idx, 3);
        row.CB_PV_VGAT = all_layer_subtype_counts(area_idx, layer_idx, 4);
        layer_totals_by_area = [layer_totals_by_area; row];
    end
end

writetable(layer_totals_by_area, fullfile(output_dir, ...
           sprintf('VGAT_%s_Layer_Totals_By_Area.csv', marker)));

fprintf('Layer totals table saved!\n');

%% Print summary statistics
fprintf('\n========================================\n');
fprintf('=== LAYER-BASED SUMMARY STATISTICS ===\n');
fprintf('========================================\n');

for area_idx = 1:n_areas
    current_area = unique_areas{area_idx};
    fprintf('\n--- AREA: %s ---\n', current_area);
    area_total = sum(all_layer_counts(area_idx, :));
    fprintf('Total VGAT+ %s colocalization: %d\n', marker_full, area_total);
    
    for layer_idx = 1:n_layers
        layer_count = all_layer_counts(area_idx, layer_idx);
        if layer_count > 0
            layer_pct = 100 * layer_count / area_total;
            fprintf('\n  %s Layer: %d puncta (%.1f%% of area)\n', ...
                    unique_layers{layer_idx}, layer_count, layer_pct);
            
            fprintf('    Subtypes:\n');
            for subtype_idx = 1:4
                count = all_layer_subtype_counts(area_idx, layer_idx, subtype_idx);
                pct = 100 * count / layer_count;
                fprintf('      %-15s: %5d (%.1f%%)\n', ...
                        vgat_subtypes{subtype_idx}, count, pct);
            end
        end
    end
end

fprintf('\n========================================\n');
fprintf('=== LAYER ANALYSIS COMPLETE ===\n');
fprintf('All figures and tables saved to: %s\n', output_dir);
fprintf('========================================\n');