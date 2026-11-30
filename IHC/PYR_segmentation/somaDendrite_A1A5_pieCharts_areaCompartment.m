%% VGAT Colocalization Pie Charts by Compartment and Subtype
clc;clear;close all;
%%

% % For A1 analysis
data = readtable('countsProportions_allData_withA1overlap.csv');

% For A5 analysis
% data = readtable('countsProportions_allData_withA5overlap.csv');

VarNames = data.Properties.VariableNames;

%% Determine which marker we're analyzing (A1 or A5)
if any(contains(VarNames, 'A5'))
    marker = 'A5';
    marker_full = 'Alpha5';
else
    marker = 'A1';
    marker_full = 'Alpha1';
end

fprintf('Analyzing %s colocalization data...\n', marker_full);

%% Define compartments and VGAT subtypes
compartments = {'Distal Dendrite', 'Proximal Dendrite', 'Soma'};
compartment_labels = {'distalDendrite', 'proximalDendrite', 'soma'};
vgat_subtypes = {'VGAT Only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};

%% Filter data and aggregate by compartment
% Initialize arrays
compartment_counts = zeros(1, 3);
subtype_counts = zeros(3, 4); % 3 compartments x 4 subtypes

for comp_idx = 1:3
    comp_label = compartment_labels{comp_idx};
    
    % Filter rows for this compartment
    comp_data = data(strcmpi(data.Compartment, comp_label), :);
    
    if isempty(comp_data)
        fprintf('Warning: No data found for compartment "%s"\n', comp_label);
        continue;
    end
    
    % Total VGAT+ puncta colocalizing with marker in this compartment
    compartment_counts(comp_idx) = sum(comp_data.(['total' marker 'VGAT']), 'omitnan');
    
    % Subtype breakdown for this compartment
    subtype_counts(comp_idx, 1) = sum(comp_data.(['total' marker 'VGATonly']), 'omitnan');
    subtype_counts(comp_idx, 2) = sum(comp_data.(['total' marker 'CBVGAT']), 'omitnan');
    subtype_counts(comp_idx, 3) = sum(comp_data.(['total' marker 'PVVGAT']), 'omitnan');
    subtype_counts(comp_idx, 4) = sum(comp_data.(['total' marker 'CBPVVGAT']), 'omitnan');
end

%% Check if we have data
if sum(compartment_counts) == 0
    error('No colocalization data found. Check your data file and column names.');
end

%% Create figure with pie charts
figure('Position', [100, 100, 1200, 900]);
set(gcf, 'Color', 'w');

%% Define colors
colors_main = [0.2 0.4 0.8;   % Distal - Blue
               0.4 0.7 0.4;   % Proximal - Green
               0.9 0.5 0.3];  % Soma - Orange

colors_subtypes = [0.7 0.7 0.7;   % VGAT only - Gray
                   0.3 0.6 0.8;   % CB+VGAT+ - Light Blue
                   0.8 0.3 0.5;   % PV+VGAT+ - Pink
                   0.6 0.2 0.7];  % CB+PV+VGAT+ - Purple

%% Main pie chart - VGAT+ puncta by compartment
subplot(2, 2, 1)
p = pie(compartment_counts);

% Customize colors and appearance
for i = 1:2:length(p)
    color_idx = (i+1)/2;
    p(i).FaceColor = colors_main(color_idx, :);
    p(i).EdgeColor = 'w';
    p(i).LineWidth = 2;
end

% Add labels with percentages and counts
for i = 2:2:length(p)
    label_idx = i/2;
    pct = 100 * compartment_counts(label_idx) / sum(compartment_counts);
    p(i).String = sprintf('%s\n%.1f%%\n(n=%d)', ...
        compartments{label_idx}, pct, compartment_counts(label_idx));
    p(i).FontSize = 11;
    p(i).FontWeight = 'bold';
end

title(sprintf('VGAT+ Puncta Colocalizing with %s\nby Compartment', marker_full), ...
      'FontSize', 14, 'FontWeight', 'bold');

%% Create subtype pie charts for each compartment
subplot_positions = [2, 3, 4];

for comp_idx = 1:3
    subplot(2, 2, subplot_positions(comp_idx))

    % Get counts for this compartment
    counts = subtype_counts(comp_idx, :);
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

        title(sprintf('%s\nSubtype Breakdown (n=%d)', ...
              compartments{comp_idx}, total_count), ...
              'FontSize', 12, 'FontWeight', 'bold');
    else
        % No data for this compartment
        text(0.5, 0.5, 'No Data', 'HorizontalAlignment', 'center', ...
             'FontSize', 14, 'Color', [0.5 0.5 0.5]);
        axis off
        title(sprintf('%s\nSubtype Breakdown', compartments{comp_idx}), ...
              'FontSize', 12, 'FontWeight', 'bold');
    end
end





%% Add overall figure title
sgtitle(sprintf('VGAT+ Puncta Colocalization with %s: Compartment Distribution and Subtype Breakdown', ...
        marker_full), 'FontSize', 16, 'FontWeight', 'bold');

%% Save figure
output_dir = './figures';
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_PieCharts.png', marker)), 'png');
% saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_PieCharts.fig', marker)), 'fig');
saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_PieCharts.svg', marker)), 'svg');
exportgraphics(gcf,fullfile(output_dir, sprintf('VGAT_%s_Colocalization_PieCharts.eps', marker)),"Resolution",300,"ContentType","vector");
fprintf('\nPie charts created and saved successfully!\n');
fprintf('Saved to: %s\n', output_dir);


%% Create subtype stacked bar charts for each compartment
figure;
subplot_positions = [2, 3, 4];

% Prepare data for stacked bar chart - convert to percentages
bar_data = zeros(3, length(vgat_subtypes));
for comp_idx = 1:3
    total_count = sum(subtype_counts(comp_idx, :));
    if total_count > 0
        bar_data(comp_idx, :) = 100 * subtype_counts(comp_idx, :) / total_count;
    end
end

% Create the stacked bar chart
subplot(2, 2, [2 3 4]) % Use combined subplot space for better visibility
h = bar(bar_data, 'stacked');

% Customize colors for each subtype
for i = 1:length(vgat_subtypes)
    h(i).FaceColor = colors_subtypes(i, :);
    h(i).EdgeColor = 'w';
    h(i).LineWidth = 1.5;
end

% Customize axes
set(gca, 'XTickLabel', compartments);
xlabel('Compartment', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Percentage of VGAT Puncta (%)', 'FontSize', 11, 'FontWeight', 'bold');
title('VGAT Subtype Distribution by Compartment', 'FontSize', 12, 'FontWeight', 'bold');
ylim([0 100]);  % Set y-axis from 0 to 100%

% Create legend
legend(vgat_subtypes, 'Location', 'bestoutside', 'FontSize', 9);

% Add percentage labels and counts on bars
for comp_idx = 1:3
    total_count = sum(subtype_counts(comp_idx, :));
    if total_count > 0
        cumulative = 0;
        for subtype_idx = 1:length(vgat_subtypes)
            count = subtype_counts(comp_idx, subtype_idx);
            if count > 0
                pct = 100 * count / total_count;
                y_pos = cumulative + pct/2;
                % Only show label if percentage is substantial enough
                if pct >= 5  % Show label if >= 5%
                    text(comp_idx, y_pos, sprintf('%.1f%%\n(n=%d)', pct, count), ...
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

saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_areaCompartment_stackedBars.png', marker)), 'png');
% saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_areaCompartment_stackedBars.fig', marker)), 'fig');
saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_areaCompartment_stackedBars.svg', marker)), 'svg');
exportgraphics(gcf,fullfile(output_dir, sprintf('VGAT_%s_Colocalization_areaCompartment_stackedBars.eps', marker)),"Resolution",300,"ContentType","vector");
fprintf('\nStacked bars created and saved successfully!\n');
fprintf('Saved to: %s\n', output_dir);

%% Print detailed summary statistics
fprintf('\n========================================\n');
fprintf('=== SUMMARY STATISTICS ===\n');
fprintf('========================================\n');
fprintf('Marker: %s\n', marker_full);
fprintf('Total VGAT+ puncta colocalizing with %s: %d\n\n', marker_full, sum(compartment_counts));

for i = 1:3
    pct = 100 * compartment_counts(i) / sum(compartment_counts);
    fprintf('--- %s ---\n', upper(compartments{i}));
    fprintf('  Total: %d (%.1f%% of all compartments)\n', compartment_counts(i), pct);
    
    if sum(subtype_counts(i, :)) > 0
        fprintf('  Subtype Distribution:\n');
        for j = 1:4
            sub_pct = 100 * subtype_counts(i, j) / sum(subtype_counts(i, :));
            sub_pct_total = 100 * subtype_counts(i, j) / sum(compartment_counts);
            fprintf('    %-15s: %5d (%.1f%% of compartment, %.1f%% of total)\n', ...
                    vgat_subtypes{j}, subtype_counts(i, j), sub_pct, sub_pct_total);
        end
    else
        fprintf('  No subtype data available\n');
    end
    fprintf('\n');
end

fprintf('========================================\n');

%% Create summary table and save
summary_table = table();
for i = 1:3
    for j = 1:4
        row = table();
        row.Compartment = compartments(i);
        row.Subtype = vgat_subtypes(j);
        row.Count = subtype_counts(i, j);
        row.PercentOfCompartment = 100 * subtype_counts(i, j) / sum(subtype_counts(i, :));
        row.PercentOfTotal = 100 * subtype_counts(i, j) / sum(compartment_counts);
        summary_table = [summary_table; row];
    end
end

writetable(summary_table, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_Summary.csv', marker)));
fprintf('Summary table saved to: %s\n', ...
        fullfile(output_dir, sprintf('VGAT_%s_Colocalization_Summary.csv', marker)));

%% ========================================================================
%% AREA-SPECIFIC PIE CHARTS
%% ========================================================================
% Get unique areas in the dataset
unique_areas = unique(data.Area);
unique_areas = unique_areas(~cellfun(@isempty, unique_areas)); % Remove empty entries

fprintf('\n========================================\n');
fprintf('=== GENERATING AREA-SPECIFIC PIE CHARTS ===\n');
fprintf('========================================\n');
fprintf('Found %d unique brain areas\n', length(unique_areas));

% Loop through each area and create separate figure
for area_idx = 1:length(unique_areas)
    current_area = unique_areas{area_idx};
    fprintf('Processing area: %s\n', current_area);
    
    % Filter data for current area
    area_data = data(strcmp(data.Area, current_area), :);
    
    % Initialize arrays for this area
    area_compartment_counts = zeros(1, 3);
    area_subtype_counts = zeros(3, 4);
    
    % Aggregate by compartment for this area
    for comp_idx = 1:3
        comp_label = compartment_labels{comp_idx};
        
        % Filter rows for this compartment within current area
        comp_area_data = area_data(strcmpi(area_data.Compartment, comp_label), :);
        
        if isempty(comp_area_data)
            continue;
        end
        
        % Total VGAT+ puncta colocalizing with marker in this compartment
        area_compartment_counts(comp_idx) = sum(comp_area_data.(['total' marker 'VGAT']), 'omitnan');
        
        % Subtype breakdown for this compartment
        area_subtype_counts(comp_idx, 1) = sum(comp_area_data.(['total' marker 'VGATonly']), 'omitnan');
        area_subtype_counts(comp_idx, 2) = sum(comp_area_data.(['total' marker 'CBVGAT']), 'omitnan');
        area_subtype_counts(comp_idx, 3) = sum(comp_area_data.(['total' marker 'PVVGAT']), 'omitnan');
        area_subtype_counts(comp_idx, 4) = sum(comp_area_data.(['total' marker 'CBPVVGAT']), 'omitnan');
    end
    
    % Check if this area has data
    if sum(area_compartment_counts) == 0
        fprintf('  Warning: No colocalization data for area %s, skipping...\n', current_area);
        continue;
    end
    
    % Create figure for this area
    figure('Position', [100 + area_idx*50, 100 + area_idx*50, 1200, 900]);
    set(gcf, 'Color', 'w');
    
    %% Main pie chart - VGAT+ puncta by compartment for this area
    subplot(2, 2, 1)
    p = pie(area_compartment_counts);
    
    % Customize colors and appearance
    for i = 1:2:length(p)
        color_idx = (i+1)/2;
        p(i).FaceColor = colors_main(color_idx, :);
        p(i).EdgeColor = 'w';
        p(i).LineWidth = 2;
    end
    
    % Add labels with percentages and counts
    for i = 2:2:length(p)
        label_idx = i/2;
        pct = 100 * area_compartment_counts(label_idx) / sum(area_compartment_counts);
        p(i).String = sprintf('%s\n%.1f%%\n(n=%d)', ...
            compartments{label_idx}, pct, area_compartment_counts(label_idx));
        p(i).FontSize = 11;
        p(i).FontWeight = 'bold';
    end
    
    %% Create subtype pie charts for each compartment
    for comp_idx = 1:3
        subplot(2, 2, subplot_positions(comp_idx))
        
        % Get counts for this compartment
        counts = area_subtype_counts(comp_idx, :);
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
            
            title(sprintf('%s\nSubtype Breakdown (n=%d)', ...
                  compartments{comp_idx}, total_count), ...
                  'FontSize', 12, 'FontWeight', 'bold');
        else
            % No data for this compartment
            text(0.5, 0.5, 'No Data', 'HorizontalAlignment', 'center', ...
                 'FontSize', 14, 'Color', [0.5 0.5 0.5]);
            axis off
            title(sprintf('%s\nSubtype Breakdown', compartments{comp_idx}), ...
                  'FontSize', 12, 'FontWeight', 'bold');
        end
    end
    
    %% Add overall figure title with area name
    sgtitle(sprintf('Area %s: VGAT+ Puncta Colocalization with %s\nCompartment Distribution and Subtype Breakdown', ...
            current_area, marker_full), 'FontSize', 16, 'FontWeight', 'bold');
    
    %% Save area-specific figure
    % Clean area name for filename (remove spaces and special characters)
    clean_area_name = regexprep(current_area, '[^\w]', '_');
    
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_PieCharts.png', marker, clean_area_name)), 'png');
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_PieCharts.svg', marker, clean_area_name)), 'svg');
    exportgraphics(gcf, fullfile(output_dir, sprintf('VGAT_%s_Area_%s_PieCharts.eps', marker, clean_area_name)), ...
                   "Resolution", 300, "ContentType", "vector");
    
    fprintf('  Saved figures for area %s\n', current_area);
    

    %% Create subtype stacked bar charts for each compartment
    figure;
    subplot_positions = [2, 3, 4];
    
    % Prepare data for stacked bar chart - convert to percentages
    bar_data = zeros(3, length(vgat_subtypes));
    for comp_idx = 1:3
        total_count = sum(area_subtype_counts(comp_idx, :));
        if total_count > 0
            bar_data(comp_idx, :) = 100 * area_subtype_counts(comp_idx, :) / total_count;
        end
    end
    
    % Create the stacked bar chart
    subplot(2, 2, [2 3 4]) % Use combined subplot space for better visibility
    h = bar(bar_data, 'stacked');
    
    % Customize colors for each subtype
    for i = 1:length(vgat_subtypes)
        h(i).FaceColor = colors_subtypes(i, :);
        h(i).EdgeColor = 'w';
        h(i).LineWidth = 1.5;
    end
    
    % Customize axes
    set(gca, 'XTickLabel', compartments);
    xlabel('Compartment', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('Percentage of VGAT Puncta (%)', 'FontSize', 11, 'FontWeight', 'bold');
    title(sprintf('%s VGAT Subtype Distribution by Compartment',current_area), 'FontSize', 12, 'FontWeight', 'bold');
    ylim([0 100]);  % Set y-axis from 0 to 100%
    
    % Create legend
    legend(vgat_subtypes, 'Location', 'bestoutside', 'FontSize', 9);
    
    % Add percentage labels and counts on bars
    for comp_idx = 1:3
        total_count = sum(area_subtype_counts(comp_idx, :));
        if total_count > 0
            cumulative = 0;
            for subtype_idx = 1:length(vgat_subtypes)
                count = area_subtype_counts(comp_idx, subtype_idx);
                if count > 0
                    pct = 100 * count / total_count;
                    y_pos = cumulative + pct/2;
                    % Only show label if percentage is substantial enough
                    if pct >= 5  % Show label if >= 5%
                        text(comp_idx, y_pos, sprintf('%.1f%%\n(n=%d)', pct, count), ...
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
    
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_%s_Colocalization_areaCompartment_stackedBars.png', current_area, marker)), 'png');
    % saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_Colocalization_areaCompartment_stackedBars.fig', marker)), 'fig');
    saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_%s_Colocalization_areaCompartment_stackedBars.svg', current_area, marker)), 'svg');
    exportgraphics(gcf,fullfile(output_dir, sprintf('VGAT_%s_%s_Colocalization_areaCompartment_stackedBars.eps', current_area, marker)),"Resolution",300,"ContentType","vector");
    fprintf('\nStacked bars created and saved successfully!\n');
    fprintf('Saved to: %s\n', output_dir);

    %% Create area-specific summary table
    area_summary_table = table();
    for i = 1:3
        for j = 1:4
            row = table();
            row.Area = {current_area};
            row.Compartment = compartments(i);
            row.Subtype = vgat_subtypes(j);
            row.Count = area_subtype_counts(i, j);
            if sum(area_subtype_counts(i, :)) > 0
                row.PercentOfCompartment = 100 * area_subtype_counts(i, j) / sum(area_subtype_counts(i, :));
            else
                row.PercentOfCompartment = 0;
            end
            row.PercentOfAreaTotal = 100 * area_subtype_counts(i, j) / sum(area_compartment_counts);
            area_summary_table = [area_summary_table; row];
        end
    end
    
    % Save area-specific summary
    writetable(area_summary_table, fullfile(output_dir, ...
               sprintf('VGAT_%s_Area_%s_Summary.csv', marker, clean_area_name)));
    
end

fprintf('\nAll area-specific pie charts created and saved successfully!\n');

%% ========================================================================
%% CREATE COMBINED AREA COMPARISON FIGURE
%% ========================================================================
fprintf('\n========================================\n');
fprintf('=== CREATING AREA COMPARISON FIGURE ===\n');
fprintf('========================================\n');

% Prepare data for all areas
n_areas = length(unique_areas);
all_areas_compartment_counts = zeros(n_areas, 3);
all_areas_subtype_counts = zeros(n_areas, 3, 4); % areas x compartments x subtypes

for area_idx = 1:n_areas
    current_area = unique_areas{area_idx};
    area_data = data(strcmp(data.Area, current_area), :);
    
    for comp_idx = 1:3
        comp_label = compartment_labels{comp_idx};
        comp_area_data = area_data(strcmpi(area_data.Compartment, comp_label), :);
        
        if ~isempty(comp_area_data)
            all_areas_compartment_counts(area_idx, comp_idx) = sum(comp_area_data.(['total' marker 'VGAT']), 'omitnan');
            all_areas_subtype_counts(area_idx, comp_idx, 1) = sum(comp_area_data.(['total' marker 'VGATonly']), 'omitnan');
            all_areas_subtype_counts(area_idx, comp_idx, 2) = sum(comp_area_data.(['total' marker 'CBVGAT']), 'omitnan');
            all_areas_subtype_counts(area_idx, comp_idx, 3) = sum(comp_area_data.(['total' marker 'PVVGAT']), 'omitnan');
            all_areas_subtype_counts(area_idx, comp_idx, 4) = sum(comp_area_data.(['total' marker 'CBPVVGAT']), 'omitnan');
        end
    end
end

% Create grouped bar chart comparing compartments across areas
figure('Position', [200, 200, 1400, 600]);
set(gcf, 'Color', 'w');

subplot(1, 2, 1)
b = bar(all_areas_compartment_counts, 'grouped');
for i = 1:3
    b(i).FaceColor = colors_main(i, :);
    b(i).EdgeColor = 'w';
    b(i).LineWidth = 1.5;
end
set(gca, 'XTickLabel', unique_areas, 'FontSize', 11);
ylabel('Number of VGAT+ Puncta', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Brain Area', 'FontSize', 13, 'FontWeight', 'bold');
title(sprintf('Compartment Distribution by Area\n%s Colocalization', marker_full), ...
      'FontSize', 14, 'FontWeight', 'bold');
legend(compartments, 'Location', 'best', 'FontSize', 10);
grid on;
box off;

% Create stacked bar showing subtype proportions across areas
subplot(1, 2, 2)
% Calculate proportions for each area
area_proportions = zeros(n_areas, 4);
for area_idx = 1:n_areas
    total_for_area = sum(squeeze(all_areas_subtype_counts(area_idx, :, :)), 'all');
    if total_for_area > 0
        for subtype_idx = 1:4
            area_proportions(area_idx, subtype_idx) = ...
                sum(all_areas_subtype_counts(area_idx, :, subtype_idx)) / total_for_area * 100;
        end
    end
end

b = bar(area_proportions, 'stacked');
for i = 1:4
    b(i).FaceColor = colors_subtypes(i, :);
    b(i).EdgeColor = 'w';
    b(i).LineWidth = 1.5;
end
set(gca, 'XTickLabel', unique_areas, 'FontSize', 11);
ylabel('Percentage (%)', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Brain Area', 'FontSize', 13, 'FontWeight', 'bold');
title(sprintf('Subtype Distribution by Area\n%s Colocalization', marker_full), ...
      'FontSize', 14, 'FontWeight', 'bold');
legend(vgat_subtypes, 'Location', 'best', 'FontSize', 10);
grid on;
box off;
ylim([0 100]);

sgtitle(sprintf('Area Comparison: VGAT+ %s Colocalization', marker_full), ...
        'FontSize', 16, 'FontWeight', 'bold');

% Save comparison figure
saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_AreaComparison.png', marker)), 'png');
saveas(gcf, fullfile(output_dir, sprintf('VGAT_%s_AreaComparison.svg', marker)), 'svg');
exportgraphics(gcf, fullfile(output_dir, sprintf('VGAT_%s_AreaComparison.eps', marker)), ...
               "Resolution", 300, "ContentType", "vector");

fprintf('Area comparison figure saved!\n');

%% Save comprehensive summary table with all areas
comprehensive_summary = table();
for area_idx = 1:n_areas
    current_area = unique_areas{area_idx};
    for i = 1:3
        for j = 1:4
            row = table();
            row.Area = {current_area};
            row.Compartment = compartments(i);
            row.Subtype = vgat_subtypes(j);
            row.Count = all_areas_subtype_counts(area_idx, i, j);
            compartment_total = sum(squeeze(all_areas_subtype_counts(area_idx, i, :)));
            if compartment_total > 0
                row.PercentOfCompartment = 100 * all_areas_subtype_counts(area_idx, i, j) / compartment_total;
            else
                row.PercentOfCompartment = 0;
            end
            area_total = all_areas_compartment_counts(area_idx, i);
            if area_total > 0
                row.PercentOfAreaCompartment = 100 * all_areas_subtype_counts(area_idx, i, j) / area_total;
            else
                row.PercentOfAreaCompartment = 0;
            end
            comprehensive_summary = [comprehensive_summary; row];
        end
    end
end

writetable(comprehensive_summary, fullfile(output_dir, ...
           sprintf('VGAT_%s_Comprehensive_AllAreas_Summary.csv', marker)));

fprintf('Comprehensive summary table saved!\n');
fprintf('\n========================================\n');
fprintf('=== ALL ANALYSES COMPLETE ===\n');
fprintf('========================================\n');