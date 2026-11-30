%%
close all
clc
clear

% data = readtable('countsProportionsDensities_A1_A5.csv');
% data = readtable('countsProportions_allData_noA1A5overlap.csv');

% For A1 analysis
data_A1 = readtable('countsProportions_allData_withA1overlap.csv');


% For A5 analysis
data_A5 = readtable('countsProportions_allData_withA5overlap.csv');
%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Colocalization with AlphA1 subunit
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = data_A1;
%% Standardized y scaling box plots 

% Box plots with scatter for Area x Compartment
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';

% Define variables and labels
density_vars = {'A1VGATDensity', 'A1VGATonlyDensity', 'A1CBVGATDensity', 'A1PVVGATDensity', 'A1CBPVVGATDensity'};
density_labels = {'Total VGAT+', 'VGAT+CB-PV-', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
areas = {'A24c', 'vA46'};
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
layers = {'Supra', 'Infra'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Calculate global max for each density variable across all conditions
global_max = zeros(1, length(density_vars));
for var_idx = 1:length(density_vars)
    all_values = data.(density_vars{var_idx});
    all_values = all_values(~isnan(all_values));
    global_max(var_idx) = max(all_values);
end

global_max = max(global_max);

% Create figure for Area x Compartment
figure('Position', [100, 100, 1500, 1000]);

for var_idx = 1:length(density_vars)
    subplot(2, 3, var_idx);
    
    % Prepare data for boxplot
    plot_data = [];
    group_labels = {};
    colors = [];
    
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            % Get data for current area-compartment combination
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Compartment, compartments{comp_idx}), :);
            
            values = current_data.(density_vars{var_idx});
            values = values(~isnan(values)); % Remove NaN values
            
            % Store data
            plot_data = [plot_data; values];
            
            % Create group labels
            comp_short = compartments{comp_idx};
            if contains(comp_short, 'distal')
                comp_short = 'Distal';
            elseif contains(comp_short, 'proximal')
                comp_short = 'Proximal';
            else
                comp_short = 'Soma';
            end
            
            group_label = sprintf('%s %s', areas{area_idx}, comp_short);
            group_labels = [group_labels; repmat({group_label}, length(values), 1)];
            
            % Store colors for scatter points
            colors = [colors; repmat(area_colors{area_idx}, length(values), 1)];
        end
    end
    
    % Create boxplot with colored fills
    h = boxplot(plot_data, group_labels, 'Colors', 'k', 'Symbol', '');
    hold on;

    unique_groups = unique(group_labels, 'stable');

    % Color the boxes based on area
    box_handles = findobj(gca, 'Tag', 'Box');
    for i = 1:length(unique_groups)
        group_name = unique_groups{i};
        if contains(group_name, 'A24c')
            set(box_handles(end-i+1), 'Color', [0 0 1], 'LineWidth', 1.5);
            % Fill the box with lighter red
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [1 0.7 0.7], 'FaceAlpha', 0.5, 'EdgeColor', [1 0 0], 'LineWidth', 1.5);            
        else % vA46
            set(box_handles(end-i+1), 'Color', [1 0 0], 'LineWidth', 1.5);
            % Fill the box with lighter blue
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [0.7 0.7 1], 'FaceAlpha', 0.5, 'EdgeColor', [0 0 1], 'LineWidth', 1.5);
        end
    end

    % Make median lines black with thickness 3
    median_handles = findobj(gca, 'Tag', 'Median');
    set(median_handles, 'Color', 'k', 'LineWidth', 3);
    
    % Add black mean dots
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        mean_val = mean(plot_data(group_idx));
        plot(i, mean_val, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
    end
    
    % Overlay scatter points and mean markers
    unique_groups = unique(group_labels, 'stable');
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        group_data = plot_data(group_idx);
        group_color = colors(find(group_idx, 1), :);
        
        % Add jitter to x-position for scatter points
        x_pos = i + 0.1 * (rand(sum(group_idx), 1) - 0.5);
        scatter(x_pos, group_data, 30, group_color, 'filled', 'MarkerFaceAlpha', 0.6, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
        
        % Add black mean marker
        group_mean = mean(group_data, 'omitnan');
        scatter(i, group_mean, 80, 'k', 'filled', 'Marker', 'o', 'LineWidth', 1);
    end
    
    % Formatting
    title(density_labels{var_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Density', 'FontSize', 10);
    xtickangle(45);
    
    % Set standardized y-axis limits using global max
    % ylim([0, global_max(var_idx) * 1.1]);
    ylim([0, global_max * 1.1]);

end

saveas(gcf, 'A1_VGAT_Colocalization_Layer_BoxScatter_areaXcompartment_standardYScale.png', 'png');
% exportgraphics(gcf,'A1_VGAT_Colocalization_BoxScatter_areaXcompartment_standardYScale.eps','Resolution',300,'ContentType','vector');
exportgraphics(gcf, fullfile(outputDir,'A1_VGAT_Colocalization_BoxScatter_areaXcompartment_standardYScale.eps'), ...
                   'Resolution', 300, 'ContentType', 'vector');



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Box plots with scatter for Area x Layer
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Create figure for Area x Layer
figure('Position', [100, 100, 1500, 1000]);

for var_idx = 1:length(density_vars)
    subplot(2, 3, var_idx);
    
    % Prepare data for boxplot
    plot_data = [];
    group_labels = {};
    colors = [];
    
    for area_idx = 1:length(areas)
        for layer_idx = 1:length(layers)
            % Get data for current area-layer combination
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{layer_idx}), :);
            
            values = current_data.(density_vars{var_idx});
            values = values(~isnan(values)); % Remove NaN values
            
            % Store data
            plot_data = [plot_data; values];
            
            % Create group labels
            layer_display = layers{layer_idx};
            if strcmp(layer_display, 'Supra')
                layer_display = 'Supragranular';
            else
                layer_display = 'Infragranular';
            end
            
            group_label = sprintf('%s %s', areas{area_idx}, layer_display);
            group_labels = [group_labels; repmat({group_label}, length(values), 1)];
            
            % Store colors for scatter points
            colors = [colors; repmat(area_colors{area_idx}, length(values), 1)];
        end
    end
    
    % Create boxplot with colored fills
    h = boxplot(plot_data, group_labels, 'Colors', 'k', 'Symbol', '');
    hold on;
      
    unique_groups = unique(group_labels, 'stable');

    % Color the boxes based on area
    box_handles = findobj(gca, 'Tag', 'Box');
    for i = 1:length(unique_groups)
        group_name = unique_groups{i};
        if contains(group_name, 'A24c')
            set(box_handles(end-i+1), 'Color', [0 0 1], 'LineWidth', 1.5);
            % Fill the box with lighter red
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [1 0.7 0.7], 'FaceAlpha', 0.5, 'EdgeColor', [1 0 0], 'LineWidth', 1.5);            
        else % vA46
            set(box_handles(end-i+1), 'Color', [1 0 0], 'LineWidth', 1.5);
            % Fill the box with lighter blue
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [0.7 0.7 1], 'FaceAlpha', 0.5, 'EdgeColor', [0 0 1], 'LineWidth', 1.5);
        end
    end

    % Make median lines black with thickness 3
    median_handles = findobj(gca, 'Tag', 'Median');
    set(median_handles, 'Color', 'k', 'LineWidth', 3);
    
    % Add black mean dots
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        mean_val = mean(plot_data(group_idx));
        plot(i, mean_val, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
    end
    
    % Overlay scatter points and mean markers
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        group_data = plot_data(group_idx);
        group_color = colors(find(group_idx, 1), :);
        
        % Add jitter to x-position for scatter points
        x_pos = i + 0.1 * (rand(sum(group_idx), 1) - 0.5);
        scatter(x_pos, group_data, 30, group_color, 'filled', 'MarkerFaceAlpha', 0.6, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
        
        % Add black mean marker
        group_mean = mean(group_data, 'omitnan');
        scatter(i, group_mean, 80, 'k', 'filled', 'Marker', 'o', 'LineWidth', 1);
    end
    
    % Formatting
    title(density_labels{var_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Density', 'FontSize', 10);
    xtickangle(45);
    
    % Set standardized y-axis limits using global max
    % ylim([0, global_max(var_idx) * 1.1]);
    ylim([0, global_max * 1.1]);

end

% Set figure backgrounds to white
set(gcf, 'Color', 'white');

saveas(gcf, 'A1_VGAT_Colocalization_Layer_BoxScatter_areaXlayer_standardYScale.png', 'png');
% exportgraphics(gcf,'VGAT_Colocalization_BoxScatter_areaXlayer_standardYScale.eps','Resolution',300,'ContentType','vector');
exportgraphics(gcf, fullfile(outputDir,'A1_VGAT_Colocalization_BoxScatter_areaXlayer_standardYScale.eps'), ...
                   'Resolution', 300, 'ContentType', 'vector');












%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Colocalization with AlphA5 subunit
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = data_A5;
%% Standardized y scaling box plots 

% Box plots with scatter for Area x Compartment
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';

% Define variables and labels
density_vars = {'A5VGATDensity', 'A5VGATonlyDensity', 'A5CBVGATDensity', 'A5PVVGATDensity', 'A5CBPVVGATDensity'};
density_labels = {'Total VGAT+', 'VGAT+CB-PV-', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
areas = {'A24c', 'vA46'};
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
layers = {'Supra', 'Infra'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Calculate global max for each density variable across all conditions
global_max = zeros(1, length(density_vars));
for var_idx = 1:length(density_vars)
    all_values = data.(density_vars{var_idx});
    all_values = all_values(~isnan(all_values));
    global_max(var_idx) = max(all_values);
end

global_max = max(global_max);

% Create figure for Area x Compartment
figure('Position', [100, 100, 1500, 1000]);

for var_idx = 1:length(density_vars)
    subplot(2, 3, var_idx);
    
    % Prepare data for boxplot
    plot_data = [];
    group_labels = {};
    colors = [];
    
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            % Get data for current area-compartment combination
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Compartment, compartments{comp_idx}), :);
            
            values = current_data.(density_vars{var_idx});
            values = values(~isnan(values)); % Remove NaN values
            
            % Store data
            plot_data = [plot_data; values];
            
            % Create group labels
            comp_short = compartments{comp_idx};
            if contains(comp_short, 'distal')
                comp_short = 'Distal';
            elseif contains(comp_short, 'proximal')
                comp_short = 'Proximal';
            else
                comp_short = 'Soma';
            end
            
            group_label = sprintf('%s %s', areas{area_idx}, comp_short);
            group_labels = [group_labels; repmat({group_label}, length(values), 1)];
            
            % Store colors for scatter points
            colors = [colors; repmat(area_colors{area_idx}, length(values), 1)];
        end
    end
    
    % Create boxplot with colored fills
    h = boxplot(plot_data, group_labels, 'Colors', 'k', 'Symbol', '');
    hold on;

    unique_groups = unique(group_labels, 'stable');

    % Color the boxes based on area
    box_handles = findobj(gca, 'Tag', 'Box');
    for i = 1:length(unique_groups)
        group_name = unique_groups{i};
        if contains(group_name, 'A24c')
            set(box_handles(end-i+1), 'Color', [0 0 1], 'LineWidth', 1.5);
            % Fill the box with lighter red
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [1 0.7 0.7], 'FaceAlpha', 0.5, 'EdgeColor', [1 0 0], 'LineWidth', 1.5);            
        else % vA46
            set(box_handles(end-i+1), 'Color', [1 0 0], 'LineWidth', 1.5);
            % Fill the box with lighter blue
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [0.7 0.7 1], 'FaceAlpha', 0.5, 'EdgeColor', [0 0 1], 'LineWidth', 1.5);
        end
    end

    % Make median lines black with thickness 3
    median_handles = findobj(gca, 'Tag', 'Median');
    set(median_handles, 'Color', 'k', 'LineWidth', 3);
    
    % Add black mean dots
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        mean_val = mean(plot_data(group_idx));
        plot(i, mean_val, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
    end
    
    % Overlay scatter points and mean markers
    unique_groups = unique(group_labels, 'stable');
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        group_data = plot_data(group_idx);
        group_color = colors(find(group_idx, 1), :);
        
        % Add jitter to x-position for scatter points
        x_pos = i + 0.1 * (rand(sum(group_idx), 1) - 0.5);
        scatter(x_pos, group_data, 30, group_color, 'filled', 'MarkerFaceAlpha', 0.6, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
        
        % Add black mean marker
        group_mean = mean(group_data, 'omitnan');
        scatter(i, group_mean, 80, 'k', 'filled', 'Marker', 'o', 'LineWidth', 1);
    end
    
    % Formatting
    title(density_labels{var_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Density', 'FontSize', 10);
    xtickangle(45);
    
    % Set standardized y-axis limits using global max
    % ylim([0, global_max(var_idx) * 1.1]);
    ylim([0, global_max * 1.1]);

end

saveas(gcf, 'A5_VGAT_Colocalization_Layer_BoxScatter_areaXcompartment_standardYScale.png', 'png');
% exportgraphics(gcf,'A5_VGAT_Colocalization_BoxScatter_areaXcompartment_standardYScale.eps','Resolution',300,'ContentType','vector');
exportgraphics(gcf, fullfile(outputDir,'A5_VGAT_Colocalization_BoxScatter_areaXcompartment_standardYScale.eps'), ...
                   'Resolution', 300, 'ContentType', 'vector');



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Box plots with scatter for Area x Layer
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Create figure for Area x Layer
figure('Position', [100, 100, 1500, 1000]);

for var_idx = 1:length(density_vars)
    subplot(2, 3, var_idx);
    
    % Prepare data for boxplot
    plot_data = [];
    group_labels = {};
    colors = [];
    
    for area_idx = 1:length(areas)
        for layer_idx = 1:length(layers)
            % Get data for current area-layer combination
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{layer_idx}), :);
            
            values = current_data.(density_vars{var_idx});
            values = values(~isnan(values)); % Remove NaN values
            
            % Store data
            plot_data = [plot_data; values];
            
            % Create group labels
            layer_display = layers{layer_idx};
            if strcmp(layer_display, 'Supra')
                layer_display = 'Supragranular';
            else
                layer_display = 'Infragranular';
            end
            
            group_label = sprintf('%s %s', areas{area_idx}, layer_display);
            group_labels = [group_labels; repmat({group_label}, length(values), 1)];
            
            % Store colors for scatter points
            colors = [colors; repmat(area_colors{area_idx}, length(values), 1)];
        end
    end
    
    % Create boxplot with colored fills
    h = boxplot(plot_data, group_labels, 'Colors', 'k', 'Symbol', '');
    hold on;
      
    unique_groups = unique(group_labels, 'stable');

    % Color the boxes based on area
    box_handles = findobj(gca, 'Tag', 'Box');
    for i = 1:length(unique_groups)
        group_name = unique_groups{i};
        if contains(group_name, 'A24c')
            set(box_handles(end-i+1), 'Color', [0 0 1], 'LineWidth', 1.5);
            % Fill the box with lighter red
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [1 0.7 0.7], 'FaceAlpha', 0.5, 'EdgeColor', [1 0 0], 'LineWidth', 1.5);            
        else % vA46
            set(box_handles(end-i+1), 'Color', [1 0 0], 'LineWidth', 1.5);
            % Fill the box with lighter blue
            patch(get(box_handles(end-i+1), 'XData'), get(box_handles(end-i+1), 'YData'), ...
                  [0.7 0.7 1], 'FaceAlpha', 0.5, 'EdgeColor', [0 0 1], 'LineWidth', 1.5);
        end
    end

    % Make median lines black with thickness 3
    median_handles = findobj(gca, 'Tag', 'Median');
    set(median_handles, 'Color', 'k', 'LineWidth', 3);
    
    % Add black mean dots
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        mean_val = mean(plot_data(group_idx));
        plot(i, mean_val, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
    end
    
    % Overlay scatter points and mean markers
    for i = 1:length(unique_groups)
        group_idx = strcmp(group_labels, unique_groups{i});
        group_data = plot_data(group_idx);
        group_color = colors(find(group_idx, 1), :);
        
        % Add jitter to x-position for scatter points
        x_pos = i + 0.1 * (rand(sum(group_idx), 1) - 0.5);
        scatter(x_pos, group_data, 30, group_color, 'filled', 'MarkerFaceAlpha', 0.6, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
        
        % Add black mean marker
        group_mean = mean(group_data, 'omitnan');
        scatter(i, group_mean, 80, 'k', 'filled', 'Marker', 'o', 'LineWidth', 1);
    end
    
    % Formatting
    title(density_labels{var_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Density', 'FontSize', 10);
    xtickangle(45);
    
    % Set standardized y-axis limits using global max
    % ylim([0, global_max(var_idx) * 1.1]);
    ylim([0, global_max * 1.1]);

end

% Set figure backgrounds to white
set(gcf, 'Color', 'white');

saveas(gcf, 'A5_VGAT_Colocalization_Layer_BoxScatter_areaXlayer_standardYScale.png', 'png');
% exportgraphics(gcf,'VGAT_Colocalization_BoxScatter_areaXlayer_standardYScale.eps','Resolution',300,'ContentType','vector');
exportgraphics(gcf, fullfile(outputDir,'A5_VGAT_Colocalization_BoxScatter_areaXlayer_standardYScale.eps'), ...
                   'Resolution', 300, 'ContentType', 'vector');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Pie charts
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Pie charts AlphA1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = data_A1;

%% Pie charts for area compartment
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';
% Define compartments
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
compartment_labels = {'Distal Dendrite', 'Proximal Dendrite', 'Soma'};

% Define colors for compartments
compartment_colors = [0.2 0.6 0.8;  % Blue for distal
                      0.4 0.8 0.4;  % Green for proximal
                      0.9 0.5 0.2]; % Orange for soma

% Define label types and their corresponding data columns
label_types = {'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A1VGATonlyprop', 'A1CBVGATprop', 'A1PVVGATprop', 'A1CBPVVGATprop'};

% Create one figure for each label type with three pie charts (one per compartment)
for label_idx = 1:length(label_types)
    
    % Create new figure for this label type
    figure('Position', [100 + (label_idx-1)*50, 100 + (label_idx-1)*50, 1400, 500]);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Create three subplots (one for each compartment)
    for comp_idx = 1:length(compartments)
        subplot(1, 3, comp_idx);
        
        % Filter data for current compartment (across all areas)
        current_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A1
        mean_prop_A1 = mean(proportion_values, 'omitnan');
        mean_prop_noA1 = 1 - mean_prop_A1;
        
        % Data for pie chart: [With A1, Without A1]
        pie_data = [mean_prop_A1, mean_prop_noA1];
        
        % % Create pie chart
        p = pie(pie_data);
        
        % Customize colors: compartment color for "with A1", light gray for "without A1"
        p(1).FaceColor = compartment_colors(comp_idx, :);
        p(3).FaceColor = [0.9 0.9 0.9];
        
        % Customize edge
        p(1).EdgeColor = 'white';
        p(3).EdgeColor = 'white';
        p(1).LineWidth = 2;
        p(3).LineWidth = 2;
        
        % Update text labels to show percentages
        p(2).String = sprintf('With A1\n%.1f%%', mean_prop_A1*100);
        p(4).String = sprintf('Without A1\n%.1f%%', mean_prop_noA1*100);
        p(2).FontSize = 11;
        p(4).FontSize = 11;
        p(2).FontWeight = 'bold';
        p(4).FontWeight = 'bold';
        
        % Add title for this compartment
        title(compartment_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');
        
        % Add sample size annotation
        n_samples = sum(~isnan(proportion_values));
        text(0, -1.4, sprintf('n = %d', n_samples), ...
             'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    
    % Add overall title
    sgtitle(sprintf('%s Codistribution with AlphA1 by Compartment', label_types{label_idx}), ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % Set figure background to white
    set(gcf, 'Color', 'white');
    
    % Save figure
    filename_base = strrep(label_types{label_idx}, '+', '');
    filename_base = strrep(filename_base, ' ', '_');
    saveas(gcf, sprintf('%s_A1_pie_by_compartment.png', filename_base), 'png');
    exportgraphics(gcf, fullfile(outputDir,sprintf('%s_A1_pie_by_compartment.eps', filename_base)), ...
                   'Resolution', 300, 'ContentType', 'vector');
end


% Alternative: If you want to plot by area separately
% Uncomment this section if you want separate figures for each area

areas = unique(data.Area);

for label_idx = 1:length(label_types)
    for area_idx = 1:length(areas)

        % Create new figure
        figure('Position', [100, 100, 1400, 500]);

        % Current data column
        current_column = data_columns{label_idx};

        % Create three subplots (one for each compartment)
        for comp_idx = 1:length(compartments)
            subplot(1, 3, comp_idx);

            % Filter data for current area and compartment
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Compartment, compartments{comp_idx}), :);

            % Get the proportion data
            proportion_values = current_data.(current_column);

            % Calculate mean proportion
            mean_prop_A1 = mean(proportion_values, 'omitnan');
            mean_prop_noA1 = 1 - mean_prop_A1;

            % Data for pie chart
            pie_data = [mean_prop_A1, mean_prop_noA1];

            % Create pie chart
            p = pie(pie_data);

            % Customize colors
            p(1).FaceColor = compartment_colors(comp_idx, :);
            p(3).FaceColor = [0.9 0.9 0.9];
            p(1).EdgeColor = 'white';
            p(3).EdgeColor = 'white';
            p(1).LineWidth = 2;
            p(3).LineWidth = 2;

            % Update text labels
            p(2).String = sprintf('With A1\n%.1f%%', mean_prop_A1*100);
            p(4).String = sprintf('Without A1\n%.1f%%', mean_prop_noA1*100);
            p(2).FontSize = 11;
            p(4).FontSize = 11;
            p(2).FontWeight = 'bold';
            p(4).FontWeight = 'bold';

            % Add title
            title(compartment_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');

            % Add sample size
            n_samples = sum(~isnan(proportion_values));
            text(0, -1.4, sprintf('n = %d', n_samples), ...
                 'HorizontalAlignment', 'center', 'FontSize', 10);
        end

        % Add overall title
        sgtitle(sprintf('%s - %s Codistribution with AlphA1', ...
                areas{area_idx}, label_types{label_idx}), ...
                'FontSize', 16, 'FontWeight', 'bold');

        % Set figure background
        set(gcf, 'Color', 'white');

        % Save figure
        filename_base = strrep(label_types{label_idx}, '+', '');
        filename_base = strrep(filename_base, ' ', '_');
        area_name = strrep(areas{area_idx}, '/', '_');
        saveas(gcf, fullfile(outputDir,sprintf('%s_%s_A1_pie_by_compartment.png', area_name, filename_base)), 'png');
        exportgraphics(gcf, fullfile(outputDir,sprintf('%s_%s_A1_pie_by_compartment.eps', area_name, filename_base)), 'Resolution', 300, 'ContentType', 'vector');
    end
end

%% Pie charts for area layer
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';
% Define compartments
layers = {'Supra', 'Infra'};
layer_labels = {'Supragranular', 'Infragranular'};

% Define colors for compartments
layer_colors = [0.2 0.6 0.8;  % Blue for distal
                      0.9 0.5 0.2]; % Orange for soma

% Define label types and their corresponding data columns
label_types = {'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A1VGATonlyprop', 'A1CBVGATprop', 'A1PVVGATprop', 'A1CBPVVGATprop'};

% Create one figure for each label type with three pie charts (one per layer)
for label_idx = 1:length(label_types)
    
    % Create new figure for this label type
    figure('Position', [100 + (label_idx-1)*50, 100 + (label_idx-1)*50, 1400, 500]);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Create three subplots (one for each layer)
    for comp_idx = 1:length(layers)
        subplot(1, 2, comp_idx);
        
        % Filter data for current layer (across all areas)
        current_data = data(strcmp(data.Layer, layers{comp_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A1
        mean_prop_A1 = mean(proportion_values, 'omitnan');
        mean_prop_noA1 = 1 - mean_prop_A1;
        
        % Data for pie chart: [With A1, Without A1]
        pie_data = [mean_prop_A1, mean_prop_noA1];
        
        % % Create pie chart
        p = pie(pie_data);
        
        % Customize colors: layer color for "with A1", light gray for "without A1"
        p(1).FaceColor = layer_colors(comp_idx, :);
        p(3).FaceColor = [0.9 0.9 0.9];
        
        % Customize edge
        p(1).EdgeColor = 'white';
        p(3).EdgeColor = 'white';
        p(1).LineWidth = 2;
        p(3).LineWidth = 2;
        
        % Update text labels to show percentages
        p(2).String = sprintf('With A1\n%.1f%%', mean_prop_A1*100);
        p(4).String = sprintf('Without A1\n%.1f%%', mean_prop_noA1*100);
        p(2).FontSize = 11;
        p(4).FontSize = 11;
        p(2).FontWeight = 'bold';
        p(4).FontWeight = 'bold';
        
        % Add title for this layer
        title(layer_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');
        
        % Add sample size annotation
        n_samples = sum(~isnan(proportion_values));
        text(0, -1.4, sprintf('n = %d', n_samples), ...
             'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    
    % Add overall title
    sgtitle(sprintf('%s Codistribution with AlphA1 by layer', label_types{label_idx}), ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % Set figure background to white
    set(gcf, 'Color', 'white');
    
    % Save figure
    filename_base = strrep(label_types{label_idx}, '+', '');
    filename_base = strrep(filename_base, ' ', '_');
    saveas(gcf, sprintf('%s_A1_pie_by_layer.png', filename_base), 'png');
    exportgraphics(gcf, fullfile(outputDir,sprintf('%s_A1_pie_by_layer.eps', filename_base)), ...
                   'Resolution', 300, 'ContentType', 'vector');
end


% Alternative: If you want to plot by area separately
% Uncomment this section if you want separate figures for each area

areas = unique(data.Area);

for label_idx = 1:length(label_types)
    for area_idx = 1:length(areas)

        % Create new figure
        figure('Position', [100, 100, 1400, 500]);

        % Current data column
        current_column = data_columns{label_idx};

        % Create three subplots (one for each layer)
        for comp_idx = 1:length(layers)
            subplot(1, 2, comp_idx);

            % Filter data for current area and layer
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{comp_idx}), :);

            % Get the proportion data
            proportion_values = current_data.(current_column);

            % Calculate mean proportion
            mean_prop_A1 = mean(proportion_values, 'omitnan');
            mean_prop_noA1 = 1 - mean_prop_A1;

            % Data for pie chart
            pie_data = [mean_prop_A1, mean_prop_noA1];

            % Create pie chart
            p = pie(pie_data);

            % Customize colors
            p(1).FaceColor = layer_colors(comp_idx, :);
            p(3).FaceColor = [0.9 0.9 0.9];
            p(1).EdgeColor = 'white';
            p(3).EdgeColor = 'white';
            p(1).LineWidth = 2;
            p(3).LineWidth = 2;

            % Update text labels
            p(2).String = sprintf('With A1\n%.1f%%', mean_prop_A1*100);
            p(4).String = sprintf('Without A1\n%.1f%%', mean_prop_noA1*100);
            p(2).FontSize = 11;
            p(4).FontSize = 11;
            p(2).FontWeight = 'bold';
            p(4).FontWeight = 'bold';

            % Add title
            title(layer_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');

            % Add sample size
            n_samples = sum(~isnan(proportion_values));
            text(0, -1.4, sprintf('n = %d', n_samples), ...
                 'HorizontalAlignment', 'center', 'FontSize', 10);
        end

        % Add overall title
        sgtitle(sprintf('%s - %s Codistribution with AlphA1', ...
                areas{area_idx}, label_types{label_idx}), ...
                'FontSize', 16, 'FontWeight', 'bold');

        % Set figure background
        set(gcf, 'Color', 'white');

        % Save figure
        filename_base = strrep(label_types{label_idx}, '+', '');
        filename_base = strrep(filename_base, ' ', '_');
        area_name = strrep(areas{area_idx}, '/', '_');
        saveas(gcf, fullfile(outputDir,sprintf('%s_%s_A1_pie_by_layer.png', area_name, filename_base)), 'png');
        exportgraphics(gcf, fullfile(outputDir,sprintf('%s_%s_A1_pie_by_layer.eps', area_name, filename_base)), 'Resolution', 300, 'ContentType', 'vector');
    end
end






%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Pie charts Alpha5
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = data_A5;

%% Pie charts for area compartment
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';
% Define compartments
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
compartment_labels = {'Distal Dendrite', 'Proximal Dendrite', 'Soma'};

% Define colors for compartments
compartment_colors = [0.2 0.6 0.8;  % Blue for distal
                      0.4 0.8 0.4;  % Green for proximal
                      0.9 0.5 0.2]; % Orange for soma

% Define label types and their corresponding data columns
label_types = {'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A5VGATonlyprop', 'A5CBVGATprop', 'A5PVVGATprop', 'A5CBPVVGATprop'};

% Create one figure for each label type with three pie charts (one per compartment)
for label_idx = 1:length(label_types)
    
    % Create new figure for this label type
    figure('Position', [100 + (label_idx-1)*50, 100 + (label_idx-1)*50, 1400, 500]);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Create three subplots (one for each compartment)
    for comp_idx = 1:length(compartments)
        subplot(1, 3, comp_idx);
        
        % Filter data for current compartment (across all areas)
        current_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A5
        mean_prop_A5 = mean(proportion_values, 'omitnan');
        mean_prop_noA5 = 1 - mean_prop_A5;
        
        % Data for pie chart: [With A5, Without A5]
        pie_data = [mean_prop_A5, mean_prop_noA5];
        
        % % Create pie chart
        p = pie(pie_data);
        
        % Customize colors: compartment color for "with A5", light gray for "without A5"
        p(1).FaceColor = compartment_colors(comp_idx, :);
        p(3).FaceColor = [0.9 0.9 0.9];
        
        % Customize edge
        p(1).EdgeColor = 'white';
        p(3).EdgeColor = 'white';
        p(1).LineWidth = 2;
        p(3).LineWidth = 2;
        
        % Update text labels to show percentages
        p(2).String = sprintf('With A5\n%.1f%%', mean_prop_A5*100);
        p(4).String = sprintf('Without A5\n%.1f%%', mean_prop_noA5*100);
        p(2).FontSize = 11;
        p(4).FontSize = 11;
        p(2).FontWeight = 'bold';
        p(4).FontWeight = 'bold';
        
        % Add title for this compartment
        title(compartment_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');
        
        % Add sample size annotation
        n_samples = sum(~isnan(proportion_values));
        text(0, -1.4, sprintf('n = %d', n_samples), ...
             'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    
    % Add overall title
    sgtitle(sprintf('%s Codistribution with AlphA5 by Compartment', label_types{label_idx}), ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % Set figure background to white
    set(gcf, 'Color', 'white');
    
    % Save figure
    filename_base = strrep(label_types{label_idx}, '+', '');
    filename_base = strrep(filename_base, ' ', '_');
    saveas(gcf, sprintf('%s_A5_pie_by_compartment.png', filename_base), 'png');
    exportgraphics(gcf, fullfile(outputDir,sprintf('%s_A5_pie_by_compartment.eps', filename_base)), ...
                   'Resolution', 300, 'ContentType', 'vector');
end


% Alternative: If you want to plot by area separately
% Uncomment this section if you want separate figures for each area

areas = unique(data.Area);

for label_idx = 1:length(label_types)
    for area_idx = 1:length(areas)

        % Create new figure
        figure('Position', [100, 100, 1400, 500]);

        % Current data column
        current_column = data_columns{label_idx};

        % Create three subplots (one for each compartment)
        for comp_idx = 1:length(compartments)
            subplot(1, 3, comp_idx);

            % Filter data for current area and compartment
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Compartment, compartments{comp_idx}), :);

            % Get the proportion data
            proportion_values = current_data.(current_column);

            % Calculate mean proportion
            mean_prop_A5 = mean(proportion_values, 'omitnan');
            mean_prop_noA5 = 1 - mean_prop_A5;

            % Data for pie chart
            pie_data = [mean_prop_A5, mean_prop_noA5];

            % Create pie chart
            p = pie(pie_data);

            % Customize colors
            p(1).FaceColor = compartment_colors(comp_idx, :);
            p(3).FaceColor = [0.9 0.9 0.9];
            p(1).EdgeColor = 'white';
            p(3).EdgeColor = 'white';
            p(1).LineWidth = 2;
            p(3).LineWidth = 2;

            % Update text labels
            p(2).String = sprintf('With A5\n%.1f%%', mean_prop_A5*100);
            p(4).String = sprintf('Without A5\n%.1f%%', mean_prop_noA5*100);
            p(2).FontSize = 11;
            p(4).FontSize = 11;
            p(2).FontWeight = 'bold';
            p(4).FontWeight = 'bold';

            % Add title
            title(compartment_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');

            % Add sample size
            n_samples = sum(~isnan(proportion_values));
            text(0, -1.4, sprintf('n = %d', n_samples), ...
                 'HorizontalAlignment', 'center', 'FontSize', 10);
        end

        % Add overall title
        sgtitle(sprintf('%s - %s Codistribution with AlphA5', ...
                areas{area_idx}, label_types{label_idx}), ...
                'FontSize', 16, 'FontWeight', 'bold');

        % Set figure background
        set(gcf, 'Color', 'white');

        % Save figure
        filename_base = strrep(label_types{label_idx}, '+', '');
        filename_base = strrep(filename_base, ' ', '_');
        area_name = strrep(areas{area_idx}, '/', '_');
        saveas(gcf, fullfile(outputDir,sprintf('%s_%s_A5_pie_by_compartment.png', area_name, filename_base)), 'png');
        exportgraphics(gcf, fullfile(outputDir,sprintf('%s_%s_A5_pie_by_compartment.eps', area_name, filename_base)), 'Resolution', 300, 'ContentType', 'vector');
    end
end

%% Pie charts for area layer
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';
% Define compartments
layers = {'Supra', 'Infra'};
layer_labels = {'Supragranular', 'Infragranular'};

% Define colors for compartments
layer_colors = [0.2 0.6 0.8;  % Blue for distal
                      0.9 0.5 0.2]; % Orange for soma

% Define label types and their corresponding data columns
label_types = {'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A5VGATonlyprop', 'A5CBVGATprop', 'A5PVVGATprop', 'A5CBPVVGATprop'};

% Create one figure for each label type with three pie charts (one per layer)
for label_idx = 1:length(label_types)
    
    % Create new figure for this label type
    figure('Position', [100 + (label_idx-1)*50, 100 + (label_idx-1)*50, 1400, 500]);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Create three subplots (one for each layer)
    for comp_idx = 1:length(layers)
        subplot(1, 2, comp_idx);
        
        % Filter data for current layer (across all areas)
        current_data = data(strcmp(data.Layer, layers{comp_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A5
        mean_prop_A5 = mean(proportion_values, 'omitnan');
        mean_prop_noA5 = 1 - mean_prop_A5;
        
        % Data for pie chart: [With A5, Without A5]
        pie_data = [mean_prop_A5, mean_prop_noA5];
        
        % % Create pie chart
        p = pie(pie_data);
        
        % Customize colors: layer color for "with A5", light gray for "without A5"
        p(1).FaceColor = layer_colors(comp_idx, :);
        p(3).FaceColor = [0.9 0.9 0.9];
        
        % Customize edge
        p(1).EdgeColor = 'white';
        p(3).EdgeColor = 'white';
        p(1).LineWidth = 2;
        p(3).LineWidth = 2;
        
        % Update text labels to show percentages
        p(2).String = sprintf('With A5\n%.1f%%', mean_prop_A5*100);
        p(4).String = sprintf('Without A5\n%.1f%%', mean_prop_noA5*100);
        p(2).FontSize = 11;
        p(4).FontSize = 11;
        p(2).FontWeight = 'bold';
        p(4).FontWeight = 'bold';
        
        % Add title for this layer
        title(layer_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');
        
        % Add sample size annotation
        n_samples = sum(~isnan(proportion_values));
        text(0, -1.4, sprintf('n = %d', n_samples), ...
             'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    
    % Add overall title
    sgtitle(sprintf('%s Codistribution with AlphA5 by layer', label_types{label_idx}), ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % Set figure background to white
    set(gcf, 'Color', 'white');
    
    % Save figure
    filename_base = strrep(label_types{label_idx}, '+', '');
    filename_base = strrep(filename_base, ' ', '_');
    saveas(gcf, sprintf('%s_A5_pie_by_layer.png', filename_base), 'png');
    exportgraphics(gcf, fullfile(outputDir,sprintf('%s_A5_pie_by_layer.eps', filename_base)), ...
                   'Resolution', 300, 'ContentType', 'vector');
end


% Alternative: If you want to plot by area separately
% Uncomment this section if you want separate figures for each area

areas = unique(data.Area);

for label_idx = 1:length(label_types)
    for area_idx = 1:length(areas)

        % Create new figure
        figure('Position', [100, 100, 1400, 500]);

        % Current data column
        current_column = data_columns{label_idx};

        % Create three subplots (one for each layer)
        for comp_idx = 1:length(layers)
            subplot(1, 2, comp_idx);

            % Filter data for current area and layer
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{comp_idx}), :);

            % Get the proportion data
            proportion_values = current_data.(current_column);

            % Calculate mean proportion
            mean_prop_A5 = mean(proportion_values, 'omitnan');
            mean_prop_noA5 = 1 - mean_prop_A5;

            % Data for pie chart
            pie_data = [mean_prop_A5, mean_prop_noA5];

            % Create pie chart
            p = pie(pie_data);

            % Customize colors
            p(1).FaceColor = layer_colors(comp_idx, :);
            p(3).FaceColor = [0.9 0.9 0.9];
            p(1).EdgeColor = 'white';
            p(3).EdgeColor = 'white';
            p(1).LineWidth = 2;
            p(3).LineWidth = 2;

            % Update text labels
            p(2).String = sprintf('With A5\n%.1f%%', mean_prop_A5*100);
            p(4).String = sprintf('Without A5\n%.1f%%', mean_prop_noA5*100);
            p(2).FontSize = 11;
            p(4).FontSize = 11;
            p(2).FontWeight = 'bold';
            p(4).FontWeight = 'bold';

            % Add title
            title(layer_labels{comp_idx}, 'FontSize', 14, 'FontWeight', 'bold');

            % Add sample size
            n_samples = sum(~isnan(proportion_values));
            text(0, -1.4, sprintf('n = %d', n_samples), ...
                 'HorizontalAlignment', 'center', 'FontSize', 10);
        end

        % Add overall title
        sgtitle(sprintf('%s - %s Codistribution with AlphA5', ...
                areas{area_idx}, label_types{label_idx}), ...
                'FontSize', 16, 'FontWeight', 'bold');

        % Set figure background
        set(gcf, 'Color', 'white');

        % Save figure
        filename_base = strrep(label_types{label_idx}, '+', '');
        filename_base = strrep(filename_base, ' ', '_');
        area_name = strrep(areas{area_idx}, '/', '_');
        saveas(gcf, fullfile(outputDir,sprintf('%s_%s_A5_pie_by_layer.png', area_name, filename_base)), 'png');
        exportgraphics(gcf, fullfile(outputDir,sprintf('%s_%s_A5_pie_by_layer.eps', area_name, filename_base)), 'Resolution', 300, 'ContentType', 'vector');
    end
end








%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Stacked Bar Plots for A1 A5 overlap with VGAT+ puncta
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Stacked bars alpha1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = data_A1;

%% Stacked bar plots for alpha1 overlap by compartment
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';

% Define compartments
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
compartment_labels = {'Distal Dendrite', 'Proximal Dendrite', 'Soma'};

% Define colors for compartments
compartment_colors = [0.2 0.6 0.8;  % Blue for distal
                      0.4 0.8 0.4;  % Green for proximal
                      0.9 0.5 0.2]; % Orange for soma

% Define label types and their corresponding data columns for alphA1
label_types = {'Total VGAT','VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A1VGATprop', 'A1VGATonlyprop', 'A1CBVGATprop', 'A1PVVGATprop', 'A1CBPVVGATprop'};

% Create figure with subplots for each marker type
figure('Position', [100, 100, 1400, 400]);

for label_idx = 1:length(label_types)
    subplot(1, 5, label_idx);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Initialize matrix for stacked bar: rows = compartments, cols = [With A1, Without A1]
    bar_data = zeros(length(compartments), 2);
    n_samples = zeros(length(compartments), 1);
    
    % Collect data for each compartment
    for comp_idx = 1:length(compartments)
        % Filter data for current compartment (across all areas)
        current_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A1
        mean_prop_A1 = mean(proportion_values, 'omitnan');
        mean_prop_noA1 = 1 - mean_prop_A1;
        
        % Store in matrix: [With A1, Without A1]
        bar_data(comp_idx, :) = [mean_prop_A1, mean_prop_noA1];
        
        % Store sample size
        n_samples(comp_idx) = sum(~isnan(proportion_values));
    end
    
    % Create stacked bar plot
    b = bar(bar_data, 'stacked', 'BarWidth', 0.7);
    
    % Customize colors
    b(1).FaceColor = [0.3 0.3 0.8];  % Dark blue for "With A1"
    b(2).FaceColor = [0.9 0.9 0.9];  % Light gray for "Without A1"
    b(1).EdgeColor = 'white';
    b(2).EdgeColor = 'white';
    b(1).LineWidth = 1.5;
    b(2).LineWidth = 1.5;
    
    % Customize axes
    set(gca, 'XTickLabel', compartment_labels, 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Proportion', 'FontSize', 11, 'FontWeight', 'bold');
    ylim([0 1]);
    yticks(0:0.2:1);
    yticklabels({'0%', '20%', '40%', '60%', '80%', '100%'});
    
    % Add title
    title(label_types{label_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    
    % Add legend only to the first subplot
    if label_idx == 1
        legend({'With α1', 'Without α1'}, 'Location', 'northeast', 'FontSize', 9);
    end
    
    % Add sample sizes as text annotations below each bar
    for comp_idx = 1:length(compartments)
        text(comp_idx, -0.08, sprintf('n=%d', n_samples(comp_idx)), ...
             'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    end
    
    % Add percentage labels on bars
    for comp_idx = 1:length(compartments)
        % Label for "With A1" section
        if bar_data(comp_idx, 1) > 0.05  % Only show if segment is large enough
            text(comp_idx, bar_data(comp_idx, 1)/2, ...
                 sprintf('%.1f%%', bar_data(comp_idx, 1)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', 'white');
        end
        
        % Label for "Without A1" section
        if bar_data(comp_idx, 2) > 0.05  % Only show if segment is large enough
            text(comp_idx, bar_data(comp_idx, 1) + bar_data(comp_idx, 2)/2, ...
                 sprintf('%.1f%%', bar_data(comp_idx, 2)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', [0.3 0.3 0.3]);
        end
    end
    
    % Grid for readability
    grid on;
    set(gca, 'Layer', 'top', 'GridAlpha', 0.3);
    box on;
end

% Add overall title
sgtitle('Codistribution with α1 by Compartment', 'FontSize', 14, 'FontWeight', 'bold');

% Set figure background to white
set(gcf, 'Color', 'white');

% Save figure
saveas(gcf, fullfile(outputDir, 'A1_stacked_bar_by_compartment.png'), 'png');
exportgraphics(gcf, fullfile(outputDir, 'A1_stacked_bar_by_compartment.eps'), ...
               'Resolution', 300, 'ContentType', 'vector');


%% Stacked bar plots for alphA1 overlap by layer
figure('Position', [100, 100, 1400, 400]);

% Define layers
layers = {'Supra', 'Infra'};
layer_labels = {'Supragranular', 'Infragranular'};

% Define label types and their corresponding data columns for alphA1
label_types = {'Total VGAT','VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A1VGATprop', 'A1VGATonlyprop', 'A1CBVGATprop', 'A1PVVGATprop', 'A1CBPVVGATprop'};

for label_idx = 1:length(label_types)
    subplot(1, 5, label_idx);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Initialize matrix for stacked bar: rows = layers, cols = [With A1, Without A1]
    bar_data = zeros(length(layers), 2);
    n_samples = zeros(length(layers), 1);
    
    % Collect data for each layer
    for layer_idx = 1:length(layers)
        % Filter data for current layer (across all areas)
        current_data = data(strcmp(data.Layer, layers{layer_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A1
        mean_prop_A1 = mean(proportion_values, 'omitnan');
        mean_prop_noA1 = 1 - mean_prop_A1;
        
        % Store in matrix: [With A1, Without A1]
        bar_data(layer_idx, :) = [mean_prop_A1, mean_prop_noA1];
        
        % Store sample size
        n_samples(layer_idx) = sum(~isnan(proportion_values));
    end
    
    % Create stacked bar plot
    b = bar(bar_data, 'stacked', 'BarWidth', 0.6);
    
    % Customize colors
    b(1).FaceColor = [0.8 0.3 0.3];  % Red for "With A1"
    b(2).FaceColor = [0.9 0.9 0.9];  % Light gray for "Without A1"
    b(1).EdgeColor = 'white';
    b(2).EdgeColor = 'white';
    b(1).LineWidth = 1.5;
    b(2).LineWidth = 1.5;
    
    % Customize axes
    set(gca, 'XTickLabel', layer_labels, 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Proportion', 'FontSize', 11, 'FontWeight', 'bold');
    ylim([0 1]);
    yticks(0:0.2:1);
    yticklabels({'0%', '20%', '40%', '60%', '80%', '100%'});
    
    % Add title
    title(label_types{label_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    
    % Add legend only to the first subplot
    if label_idx == 1
        legend({'With α1', 'Without α1'}, 'Location', 'northeast', 'FontSize', 9);
    end
    
    % Add sample sizes as text annotations below each bar
    for layer_idx = 1:length(layers)
        text(layer_idx, -0.08, sprintf('n=%d', n_samples(layer_idx)), ...
             'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    end
    
    % Add percentage labels on bars
    for layer_idx = 1:length(layers)
        % Label for "With A1" section
        if bar_data(layer_idx, 1) > 0.05
            text(layer_idx, bar_data(layer_idx, 1)/2, ...
                 sprintf('%.1f%%', bar_data(layer_idx, 1)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', 'white');
        end
        
        % Label for "Without A1" section
        if bar_data(layer_idx, 2) > 0.05
            text(layer_idx, bar_data(layer_idx, 1) + bar_data(layer_idx, 2)/2, ...
                 sprintf('%.1f%%', bar_data(layer_idx, 2)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', [0.3 0.3 0.3]);
        end
    end
    
    % Grid for readability
    grid on;
    set(gca, 'Layer', 'top', 'GridAlpha', 0.3);
    box on;
end

% Add overall title
sgtitle('Codistribution with α1 by Layer', 'FontSize', 14, 'FontWeight', 'bold');

% Set figure background to white
set(gcf, 'Color', 'white');

% Save figure
saveas(gcf, fullfile(outputDir, 'A1_stacked_bar_by_layer.png'), 'png');
exportgraphics(gcf, fullfile(outputDir, 'A1_stacked_bar_by_layer.eps'), ...
               'Resolution', 300, 'ContentType', 'vector');







%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Stacked bars alpha5
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = data_A5;

%% Stacked bar plots for alpha5 overlap by compartment
outputDir = 'H:\SomaDendriteSegmentation\Megan_SomaDendriteROIs_FIJI\stats_qupathData_somaDendrite_allData';

% Define compartments
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
compartment_labels = {'Distal Dendrite', 'Proximal Dendrite', 'Soma'};

% Define colors for compartments
compartment_colors = [0.2 0.6 0.8;  % Blue for distal
                      0.4 0.8 0.4;  % Green for proximal
                      0.9 0.5 0.2]; % Orange for soma

% Define label types and their corresponding data columns
label_types = {'Total VGAT', 'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A5VGATprop', 'A5VGATonlyprop', 'A5CBVGATprop', 'A5PVVGATprop', 'A5CBPVVGATprop'};

% Create figure with subplots for each marker type
figure('Position', [100, 100, 1400, 400]);

for label_idx = 1:length(label_types)
    subplot(1, 5, label_idx);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Initialize matrix for stacked bar: rows = compartments, cols = [With A5, Without A5]
    bar_data = zeros(length(compartments), 2);
    n_samples = zeros(length(compartments), 1);
    
    % Collect data for each compartment
    for comp_idx = 1:length(compartments)
        % Filter data for current compartment (across all areas)
        current_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A5
        mean_prop_A5 = mean(proportion_values, 'omitnan');
        mean_prop_noA5 = 1 - mean_prop_A5;
        
        % Store in matrix: [With A5, Without A5]
        bar_data(comp_idx, :) = [mean_prop_A5, mean_prop_noA5];
        
        % Store sample size
        n_samples(comp_idx) = sum(~isnan(proportion_values));
    end
    
    % Create stacked bar plot
    b = bar(bar_data, 'stacked', 'BarWidth', 0.7);
    
    % Customize colors
    b(1).FaceColor = [0.3 0.3 0.8];  % Dark blue for "With A5"
    b(2).FaceColor = [0.9 0.9 0.9];  % Light gray for "Without A5"
    b(1).EdgeColor = 'white';
    b(2).EdgeColor = 'white';
    b(1).LineWidth = 1.5;
    b(2).LineWidth = 1.5;
    
    % Customize axes
    set(gca, 'XTickLabel', compartment_labels, 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Proportion', 'FontSize', 11, 'FontWeight', 'bold');
    ylim([0 1]);
    yticks(0:0.2:1);
    yticklabels({'0%', '20%', '40%', '60%', '80%', '100%'});
    
    % Add title
    title(label_types{label_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    
    % Add legend only to the first subplot
    if label_idx == 1
        legend({'With α5', 'Without α5'}, 'Location', 'northeast', 'FontSize', 9);
    end
    
    % Add sample sizes as text annotations below each bar
    for comp_idx = 1:length(compartments)
        text(comp_idx, -0.08, sprintf('n=%d', n_samples(comp_idx)), ...
             'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    end
    
    % Add percentage labels on bars
    for comp_idx = 1:length(compartments)
        % Label for "With A5" section
        if bar_data(comp_idx, 1) > 0.05  % Only show if segment is large enough
            text(comp_idx, bar_data(comp_idx, 1)/2, ...
                 sprintf('%.1f%%', bar_data(comp_idx, 1)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', 'white');
        end
        
        % Label for "Without A5" section
        if bar_data(comp_idx, 2) > 0.05  % Only show if segment is large enough
            text(comp_idx, bar_data(comp_idx, 1) + bar_data(comp_idx, 2)/2, ...
                 sprintf('%.1f%%', bar_data(comp_idx, 2)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', [0.3 0.3 0.3]);
        end
    end
    
    % Grid for readability
    grid on;
    set(gca, 'Layer', 'top', 'GridAlpha', 0.3);
    box on;
end

% Add overall title
sgtitle('Codistribution with α5 by Compartment', 'FontSize', 14, 'FontWeight', 'bold');

% Set figure background to white
set(gcf, 'Color', 'white');

% Save figure
saveas(gcf, fullfile(outputDir, 'A5_stacked_bar_by_compartment.png'), 'png');
exportgraphics(gcf, fullfile(outputDir, 'A5_stacked_bar_by_compartment.eps'), ...
               'Resolution', 300, 'ContentType', 'vector');


%% Stacked bar plots for alphA5 overlap by layer
figure('Position', [100, 100, 1400, 400]);

% Define layers
layers = {'Supra', 'Infra'};
layer_labels = {'Supragranular', 'Infragranular'};

% Define label types and their corresponding data columns
label_types = {'Total VGAT', 'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A5VGATprop', 'A5VGATonlyprop', 'A5CBVGATprop', 'A5PVVGATprop', 'A5CBPVVGATprop'};

for label_idx = 1:length(label_types)
    subplot(1, 5, label_idx);
    
    % Current data column
    current_column = data_columns{label_idx};
    
    % Initialize matrix for stacked bar: rows = layers, cols = [With A5, Without A5]
    bar_data = zeros(length(layers), 2);
    n_samples = zeros(length(layers), 1);
    
    % Collect data for each layer
    for layer_idx = 1:length(layers)
        % Filter data for current layer (across all areas)
        current_data = data(strcmp(data.Layer, layers{layer_idx}), :);
        
        % Get the proportion data for current label type
        proportion_values = current_data.(current_column);
        
        % Calculate mean proportion overlapping with A5
        mean_prop_A5 = mean(proportion_values, 'omitnan');
        mean_prop_noA5 = 1 - mean_prop_A5;
        
        % Store in matrix: [With A5, Without A5]
        bar_data(layer_idx, :) = [mean_prop_A5, mean_prop_noA5];
        
        % Store sample size
        n_samples(layer_idx) = sum(~isnan(proportion_values));
    end
    
    % Create stacked bar plot
    b = bar(bar_data, 'stacked', 'BarWidth', 0.6);
    
    % Customize colors
    b(1).FaceColor = [0.8 0.3 0.3];  % Red for "With A5"
    b(2).FaceColor = [0.9 0.9 0.9];  % Light gray for "Without A5"
    b(1).EdgeColor = 'white';
    b(2).EdgeColor = 'white';
    b(1).LineWidth = 1.5;
    b(2).LineWidth = 1.5;
    
    % Customize axes
    set(gca, 'XTickLabel', layer_labels, 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Proportion', 'FontSize', 11, 'FontWeight', 'bold');
    ylim([0 1]);
    yticks(0:0.2:1);
    yticklabels({'0%', '20%', '40%', '60%', '80%', '100%'});
    
    % Add title
    title(label_types{label_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    
    % Add legend only to the first subplot
    if label_idx == 1
        legend({'With α5', 'Without α5'}, 'Location', 'northeast', 'FontSize', 9);
    end
    
    % Add sample sizes as text annotations below each bar
    for layer_idx = 1:length(layers)
        text(layer_idx, -0.08, sprintf('n=%d', n_samples(layer_idx)), ...
             'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    end
    
    % Add percentage labels on bars
    for layer_idx = 1:length(layers)
        % Label for "With A5" section
        if bar_data(layer_idx, 1) > 0.05
            text(layer_idx, bar_data(layer_idx, 1)/2, ...
                 sprintf('%.1f%%', bar_data(layer_idx, 1)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', 'white');
        end
        
        % Label for "Without A5" section
        if bar_data(layer_idx, 2) > 0.05
            text(layer_idx, bar_data(layer_idx, 1) + bar_data(layer_idx, 2)/2, ...
                 sprintf('%.1f%%', bar_data(layer_idx, 2)*100), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                 'FontSize', 9, 'FontWeight', 'bold', 'Color', [0.3 0.3 0.3]);
        end
    end
    
    % Grid for readability
    grid on;
    set(gca, 'Layer', 'top', 'GridAlpha', 0.3);
    box on;
end

% Add overall title
sgtitle('Codistribution with α5 by Layer', 'FontSize', 14, 'FontWeight', 'bold');

% Set figure background to white
set(gcf, 'Color', 'white');

% Save figure
saveas(gcf, fullfile(outputDir, 'A5_stacked_bar_by_layer.png'), 'png');
exportgraphics(gcf, fullfile(outputDir, 'A5_stacked_bar_by_layer.eps'), ...
               'Resolution', 300, 'ContentType', 'vector');