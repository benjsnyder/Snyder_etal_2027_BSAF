clear
clc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Chi-Square Analysis of Colocalization Proportions (CORRECTED)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = readtable('countsProportions_allData_noA1A5overlap.csv');

disp('======================================= CHI-SQUARE ANALYSIS OF COLOCALIZATION PROPORTIONS =======================================');

% Define the MUTUALLY EXCLUSIVE colocalization categories
coloc_categories = {'VGATonly', 'CBVGATonly', 'PVVGATonly', 'CBPVVGAT'};
coloc_labels = {'VGAT+CB-PV-', 'CB+VGAT+PV-', 'PV+VGAT+CB-', 'CB+PV+VGAT+'};

%% Chi-Square Test: Area Effect

disp('--- Chi-Square Test: Effect of Area on Colocalization Proportions ---');

% Aggregate counts by Area
areas = unique(data.Area);
area_contingency = zeros(length(areas), length(coloc_categories));

for area_idx = 1:length(areas)
    area_data = data(strcmp(data.Area, areas{area_idx}), :);
    
    % Sum counts across all observations for this area
    % CORRECTED: Subtract totalCBPVVGAT from CB and PV categories to get exclusive counts
    area_contingency(area_idx, 1) = sum(area_data.totalVGATonly, 'omitnan');
    area_contingency(area_idx, 2) = sum(area_data.totalCBVGAT - area_data.totalCBPVVGAT, 'omitnan');
    area_contingency(area_idx, 3) = sum(area_data.totalPVVGAT - area_data.totalCBPVVGAT, 'omitnan');
    area_contingency(area_idx, 4) = sum(area_data.totalCBPVVGAT, 'omitnan');
end

% Verify totals match totalVGAT
for area_idx = 1:length(areas)
    area_data = data(strcmp(data.Area, areas{area_idx}), :);
    expected_total = sum(area_data.totalVGAT, 'omitnan');
    actual_total = sum(area_contingency(area_idx, :));
    fprintf('Area %s: Expected total VGAT = %.0f, Sum of categories = %.0f\n', ...
            areas{area_idx}, expected_total, actual_total);
end

% Perform chi-square test
[h_area, p_area, chi2_area, df_area] = chi2test_contingency(area_contingency);

fprintf('\nChi-square test for Area effect:\n');
fprintf('  Chi-square statistic: %.4f\n', chi2_area);
fprintf('  Degrees of freedom: %d\n', df_area);
fprintf('  p-value: %.6f\n', p_area);
if p_area < 0.001
    fprintf('  Result: *** (p < 0.001)\n');
elseif p_area < 0.01
    fprintf('  Result: ** (p < 0.01)\n');
elseif p_area < 0.05
    fprintf('  Result: * (p < 0.05)\n');
else
    fprintf('  Result: ns (not significant)\n');
end

% Display contingency table with proportions
area_table = array2table(area_contingency, 'VariableNames', coloc_labels, 'RowNames', areas);
disp('Contingency table (observed counts):');
disp(area_table);

% Calculate and display proportions
area_proportions = area_contingency ./ sum(area_contingency, 2);
area_prop_table = array2table(area_proportions, 'VariableNames', coloc_labels, 'RowNames', areas);
disp('Proportions:');
disp(area_prop_table);

% POST-HOC TESTS AREA (only if significant)
if p_area < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(area_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', areas);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = '';
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', areas{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Pairwise proportion tests (for Area, this is just 2 groups, 
    % so adjusted residuals are more informative, but including for completeness)
    if length(areas) > 2
        pairwise_proportion_tests(area_contingency, areas, coloc_labels);
    end
end


%% Chi-Square Test: Layer Effect

disp('--- Chi-Square Test: Effect of Layer on Colocalization Proportions ---');

layers = unique(data.Layer);
layer_contingency = zeros(length(layers), length(coloc_categories));

for layer_idx = 1:length(layers)
    layer_data = data(strcmp(data.Layer, layers{layer_idx}), :);
    
    layer_contingency(layer_idx, 1) = sum(layer_data.totalVGATonly, 'omitnan');
    layer_contingency(layer_idx, 2) = sum(layer_data.totalCBVGAT - layer_data.totalCBPVVGAT, 'omitnan');
    layer_contingency(layer_idx, 3) = sum(layer_data.totalPVVGAT - layer_data.totalCBPVVGAT, 'omitnan');
    layer_contingency(layer_idx, 4) = sum(layer_data.totalCBPVVGAT, 'omitnan');
end

[h_layer, p_layer, chi2_layer, df_layer] = chi2test_contingency(layer_contingency);

fprintf('Chi-square test for Layer effect:\n');
fprintf('  Chi-square statistic: %.4f\n', chi2_layer);
fprintf('  Degrees of freedom: %d\n', df_layer);
fprintf('  p-value: %.6f\n', p_layer);
if p_layer < 0.001
    fprintf('  Result: *** (p < 0.001)\n');
elseif p_layer < 0.01
    fprintf('  Result: ** (p < 0.01)\n');
elseif p_layer < 0.05
    fprintf('  Result: * (p < 0.05)\n');
else
    fprintf('  Result: ns (not significant)\n');
end

layer_table = array2table(layer_contingency, 'VariableNames', coloc_labels, 'RowNames', layers);
disp('Contingency table (observed counts):');
disp(layer_table);

layer_proportions = layer_contingency ./ sum(layer_contingency, 2);
layer_prop_table = array2table(layer_proportions, 'VariableNames', coloc_labels, 'RowNames', layers);
disp('Proportions:');
disp(layer_prop_table);

% POST-HOC TESTS LAYER (only if significant)
if p_area < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(layer_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', areas);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = '';
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', layers{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Pairwise proportion tests (for Layer, this is just 2 groups, 
    % so adjusted residuals are more informative, but including for completeness)
    if length(layers) > 2
        pairwise_proportion_tests(layer_contingency, layers, coloc_labels);
    end
end


%% Chi-Square Test: Compartment Effect

disp('--- Chi-Square Test: Effect of Compartment on Colocalization Proportions ---');

compartments = unique(data.Compartment);
comp_contingency = zeros(length(compartments), length(coloc_categories));

for comp_idx = 1:length(compartments)
    comp_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
    
    comp_contingency(comp_idx, 1) = sum(comp_data.totalVGATonly, 'omitnan');
    comp_contingency(comp_idx, 2) = sum(comp_data.totalCBVGAT - comp_data.totalCBPVVGAT, 'omitnan');
    comp_contingency(comp_idx, 3) = sum(comp_data.totalPVVGAT - comp_data.totalCBPVVGAT, 'omitnan');
    comp_contingency(comp_idx, 4) = sum(comp_data.totalCBPVVGAT, 'omitnan');
end

[h_comp, p_comp, chi2_comp, df_comp] = chi2test_contingency(comp_contingency);

fprintf('Chi-square test for Compartment effect:\n');
fprintf('  Chi-square statistic: %.4f\n', chi2_comp);
fprintf('  Degrees of freedom: %d\n', df_comp);
fprintf('  p-value: %.6f\n', p_comp);
if p_comp < 0.001
    fprintf('  Result: *** (p < 0.001)\n');
elseif p_comp < 0.01
    fprintf('  Result: ** (p < 0.01)\n');
elseif p_comp < 0.05
    fprintf('  Result: * (p < 0.05)\n');
else
    fprintf('  Result: ns (not significant)\n');
end

comp_table = array2table(comp_contingency, 'VariableNames', coloc_labels, 'RowNames', compartments);
disp('Contingency table (observed counts):');
disp(comp_table);

comp_proportions = comp_contingency ./ sum(comp_contingency, 2);
comp_prop_table = array2table(comp_proportions, 'VariableNames', coloc_labels, 'RowNames', compartments);
disp('Proportions:');
disp(comp_prop_table);

% POST-HOC TESTS for Compartment (only if significant)
if p_comp < 0.05
    fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
    
    % Adjusted residuals
    fprintf('\nAdjusted Residuals:\n');
    adj_res = calculate_adjusted_residuals(comp_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', compartments);
    disp(adj_res_table);
    
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = {'LESS', 'MORE'};
                direction_idx = (adj_res(i,j) > 0) + 1;
                fprintf('  %s - %s: %.2f (%s than expected)\n', ...
                    compartments{i}, coloc_labels{j}, adj_res(i,j), direction{direction_idx});
            end
        end
    end
    
    % Pairwise tests
    pairwise_proportion_tests(comp_contingency, compartments, coloc_labels);
end

%% Chi-Square Test: Area x Compartment Interaction

disp('--- Chi-Square Test: Area x Compartment Interaction ---');

area_comp_groups = {};
area_comp_contingency = [];

row_idx = 1;
for area_idx = 1:length(areas)
    for comp_idx = 1:length(compartments)
        area_comp_data = data(strcmp(data.Area, areas{area_idx}) & ...
                             strcmp(data.Compartment, compartments{comp_idx}), :);
        
        if height(area_comp_data) > 0
            area_comp_groups{row_idx} = sprintf('%s_%s', areas{area_idx}, compartments{comp_idx});
            
            area_comp_contingency(row_idx, 1) = sum(area_comp_data.totalVGATonly, 'omitnan');
            area_comp_contingency(row_idx, 2) = sum(area_comp_data.totalCBVGAT - area_comp_data.totalCBPVVGAT, 'omitnan');
            area_comp_contingency(row_idx, 3) = sum(area_comp_data.totalPVVGAT - area_comp_data.totalCBPVVGAT, 'omitnan');
            area_comp_contingency(row_idx, 4) = sum(area_comp_data.totalCBPVVGAT, 'omitnan');
            
            row_idx = row_idx + 1;
        end
    end
end

[h_axc, p_axc, chi2_axc, df_axc] = chi2test_contingency(area_comp_contingency);

fprintf('Chi-square test for Area x Compartment:\n');
fprintf('  Chi-square statistic: %.4f\n', chi2_axc);
fprintf('  Degrees of freedom: %d\n', df_axc);
fprintf('  p-value: %.6f\n', p_axc);
if p_axc < 0.001
    fprintf('  Result: *** (p < 0.001)\n');
elseif p_axc < 0.01
    fprintf('  Result: ** (p < 0.01)\n');
elseif p_axc < 0.05
    fprintf('  Result: * (p < 0.05)\n');
else
    fprintf('  Result: ns (not significant)\n');
end

axc_table = array2table(area_comp_contingency, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups');
disp('Contingency table (observed counts):');
disp(axc_table);

% % POST-HOC TESTS for Area-Compartment (only if significant)
% if p_comp < 0.05
%     fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
% 
%     % Adjusted residuals
%     fprintf('\nAdjusted Residuals:\n');
%     adj_res = calculate_adjusted_residuals(area_comp_contingency);
%     adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups);
%     disp(adj_res_table);
% 
%     fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
%     for i = 1:size(adj_res, 1)
%         for j = 1:size(adj_res, 2)
%             if abs(adj_res(i,j)) > 2
%                 direction = {'LESS', 'MORE'};
%                 direction_idx = (adj_res(i,j) > 0) + 1;
%                 fprintf('  %s - %s: %.2f (%s than expected)\n', ...
%                     area_comp_groups{i}, coloc_labels{j}, adj_res(i,j), direction{direction_idx});
%             end
%         end
%     end
% 
%     % Pairwise tests
%     pairwise_proportion_tests(area_comp_contingency, area_comp_groups, coloc_labels);
% end

% POST-HOC TESTS for Area x Compartment (only if significant)
if p_axc < 0.05
    fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
    
    % Adjusted residuals
    fprintf('\nAdjusted Residuals:\n');
    adj_res = calculate_adjusted_residuals(area_comp_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups);
    disp(adj_res_table);
    
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                if adj_res(i,j) > 0
                    direction = 'MORE';
                else
                    direction = 'LESS';
                end
                fprintf('  %s - %s: %.2f (%s than expected)\n', ...
                    area_comp_groups{i}, coloc_labels{j}, adj_res(i,j), direction);
            end
        end
    end
    
    % Pairwise tests
    pairwise_proportion_tests_interaction(area_comp_contingency, area_comp_groups, ...
        coloc_labels, areas, compartments);
end

%% Chi-Square Test: Area x Layer Interaction

disp('--- Chi-Square Test: Area x Layer Interaction ---');

area_layer_groups = {};
area_layer_contingency = [];

row_idx = 1;
for area_idx = 1:length(areas)
    for layer_idx = 1:length(layers)
        area_layer_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{layer_idx}), :);
        
        if height(area_layer_data) > 0
            area_layer_groups{row_idx} = sprintf('%s_%s', areas{area_idx}, layers{layer_idx});
            
            area_layer_contingency(row_idx, 1) = sum(area_layer_data.totalVGATonly, 'omitnan');
            area_layer_contingency(row_idx, 2) = sum(area_layer_data.totalCBVGAT - area_layer_data.totalCBPVVGAT, 'omitnan');
            area_layer_contingency(row_idx, 3) = sum(area_layer_data.totalPVVGAT - area_layer_data.totalCBPVVGAT, 'omitnan');
            area_layer_contingency(row_idx, 4) = sum(area_layer_data.totalCBPVVGAT, 'omitnan');
            
            row_idx = row_idx + 1;
        end
    end
end

[h_axl, p_axl, chi2_axl, df_axl] = chi2test_contingency(area_layer_contingency);

fprintf('Chi-square test for Area x Layer:\n');
fprintf('  Chi-square statistic: %.4f\n', chi2_axl);
fprintf('  Degrees of freedom: %d\n', df_axl);
fprintf('  p-value: %.6f\n', p_axl);
if p_axl < 0.001
    fprintf('  Result: *** (p < 0.001)\n');
elseif p_axl < 0.01
    fprintf('  Result: ** (p < 0.01)\n');
elseif p_axl < 0.05
    fprintf('  Result: * (p < 0.05)\n');
else
    fprintf('  Result: ns (not significant)\n');
end

axl_table = array2table(area_layer_contingency, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups');
disp('Contingency table (observed counts):');
disp(axl_table);

% % POST-HOC TESTS Area-Layer (only if significant)
% if p_area < 0.05
%     fprintf('\n=== POST-HOC ANALYSIS ===\n');
% 
%     % 1. Adjusted residuals
%     fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
%     adj_res = calculate_adjusted_residuals(area_layer_contingency);
%     adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups);
%     disp(adj_res_table);
% 
%     % Highlight significant cells
%     fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
%     for i = 1:size(adj_res, 1)
%         for j = 1:size(adj_res, 2)
%             if abs(adj_res(i,j)) > 2
%                 direction = '';
%                 if adj_res(i,j) > 0
%                     direction = 'MORE than expected';
%                 else
%                     direction = 'LESS than expected';
%                 end
%                 fprintf('  %s - %s: %.2f (%s)\n', area_layer_groups{i}, coloc_labels{j}, ...
%                     adj_res(i,j), direction);
%             end
%         end
%     end
% 
%     % 2. Pairwise proportion tests (for area_comp_groups, this is just 2 groups, 
%     % so adjusted residuals are more informative, but including for completeness)
%     if length(area_layer_groups) > 2
%         pairwise_proportion_tests(area_layer_contingency, area_layer_groups, coloc_labels);
%     end
% end

% POST-HOC TESTS for Area x Layer (only if significant)
if p_axl < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(area_layer_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', area_layer_groups{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Structured pairwise tests
    pairwise_proportion_tests_interaction(area_layer_contingency, area_layer_groups, ...
        coloc_labels, areas, layers);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Chi-Square Analysis: A1 Codistribution with VGAT Colocalization Types
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = readtable('countsProportions_allData_withA1overlap.csv');

% Filter to just the A1 IHC data
data = data(strcmp(data.IHC, 'A1'),:);


disp('======================================= CHI-SQUARE ANALYSIS: A1 CODISTRIBUTION =======================================');

% For each colocalization type, we'll test whether the proportion of A1+ 
% differs by Area, Layer, and Compartment
% This creates 2x2 (or larger) contingency tables: [A1+, A1-] x [groups]

coloc_types = {'VGATonly', 'CBVGATonly', 'PVVGATonly', 'CBPVVGAT'};
coloc_labels = {'VGAT+CB-PV-', 'CB+VGAT+PV-', 'PV+VGAT+CB-', 'CB+PV+VGAT+'};

%% Test 1: Area effect on A1 codistribution for each colocalization type

disp('========== AREA EFFECT ON A1 CODISTRIBUTION ==========');

areas = unique(data.Area);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A1 by Area ---\n', coloc_labels{coloc_idx});
    
    % Set up column names based on colocalization type
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A1_col = 'totalA1VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A1_col = 'totalA1CBVGAT';
        % Need to subtract triple coloc
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A1_col = 'totalA1PVVGAT';
        % Need to subtract triple coloc
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A1_col = 'totalA1CBPVVGAT';
    end
    
    % Build contingency table: rows = areas, cols = [A1+, A1-]
    area_A1_contingency = zeros(length(areas), 2);
    
    for area_idx = 1:length(areas)
        area_data = data(strcmp(data.Area, areas{area_idx}), :);
        
        if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
            % Subtract triple colocalization
            total_puncta = sum(area_data.(total_col) - area_data.(triple_col), 'omitnan');
            A1_positive = sum(area_data.(A1_col) - area_data.(A1_triple_col), 'omitnan');
        else
            total_puncta = sum(area_data.(total_col), 'omitnan');
            A1_positive = sum(area_data.(A1_col), 'omitnan');
        end
        
        A1_negative = total_puncta - A1_positive;
        
        area_A1_contingency(area_idx, 1) = A1_positive;
        area_A1_contingency(area_idx, 2) = A1_negative;
    end
    
    % Perform chi-square test
    [h, p, chi2stat, df] = chi2test_contingency(area_A1_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    % Display table
    A1_table = array2table(area_A1_contingency, ...
        'VariableNames', {'A1_positive', 'A1_negative'}, ...
        'RowNames', areas);
    disp(A1_table);
    
    % Display proportions
    proportions = area_A1_contingency(:,1) ./ sum(area_A1_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A1_positive', 'Prop_A1_negative'}, ...
        'RowNames', areas);
    disp(prop_table);
end

% POST-HOC TESTS AREA (only if significant)
if p_area < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(area_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', areas);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = '';
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', areas{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Pairwise proportion tests (for Area, this is just 2 groups, 
    % so adjusted residuals are more informative, but including for completeness)
    if length(areas) > 2
        pairwise_proportion_tests(area_contingency, areas, coloc_labels);
    end
end

%% Test 2: Layer effect on A1 codistribution for each colocalization type

disp('========== LAYER EFFECT ON A1 CODISTRIBUTION ==========');

layers = unique(data.Layer);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A1 by Layer ---\n', coloc_labels{coloc_idx});
    
    % Set up column names
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A1_col = 'totalA1VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A1_col = 'totalA1CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A1_col = 'totalA1PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A1_col = 'totalA1CBPVVGAT';
    end
    
    layer_A1_contingency = zeros(length(layers), 2);
    
    for layer_idx = 1:length(layers)
        layer_data = data(strcmp(data.Layer, layers{layer_idx}), :);
        
        if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
            total_puncta = sum(layer_data.(total_col) - layer_data.(triple_col), 'omitnan');
            A1_positive = sum(layer_data.(A1_col) - layer_data.(A1_triple_col), 'omitnan');
        else
            total_puncta = sum(layer_data.(total_col), 'omitnan');
            A1_positive = sum(layer_data.(A1_col), 'omitnan');
        end
        
        A1_negative = total_puncta - A1_positive;
        
        layer_A1_contingency(layer_idx, 1) = A1_positive;
        layer_A1_contingency(layer_idx, 2) = A1_negative;
    end
    
    [h, p, chi2stat, df] = chi2test_contingency(layer_A1_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    A1_table = array2table(layer_A1_contingency, ...
        'VariableNames', {'A1_positive', 'A1_negative'}, ...
        'RowNames', layers);
    disp(A1_table);
    
    proportions = layer_A1_contingency(:,1) ./ sum(layer_A1_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A1_positive', 'Prop_A1_negative'}, ...
        'RowNames', layers);
    disp(prop_table);
end

% POST-HOC TESTS LAYER (only if significant)
if p_area < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(layer_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', areas);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = '';
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', layers{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Pairwise proportion tests (for Layer, this is just 2 groups, 
    % so adjusted residuals are more informative, but including for completeness)
    if length(layers) > 2
        pairwise_proportion_tests(layer_contingency, layers, coloc_labels);
    end
end

%% Test 3: Compartment effect on A1 codistribution for each colocalization type

disp('========== COMPARTMENT EFFECT ON A1 CODISTRIBUTION ==========');

compartments = unique(data.Compartment);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A1 by Compartment ---\n', coloc_labels{coloc_idx});
    
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A1_col = 'totalA1VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A1_col = 'totalA1CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A1_col = 'totalA1PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A1_col = 'totalA1CBPVVGAT';
    end
    
    comp_A1_contingency = zeros(length(compartments), 2);
    
    for comp_idx = 1:length(compartments)
        comp_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
        
        if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
            total_puncta = sum(comp_data.(total_col) - comp_data.(triple_col), 'omitnan');
            A1_positive = sum(comp_data.(A1_col) - comp_data.(A1_triple_col), 'omitnan');
        else
            total_puncta = sum(comp_data.(total_col), 'omitnan');
            A1_positive = sum(comp_data.(A1_col), 'omitnan');
        end
        
        A1_negative = total_puncta - A1_positive;
        
        comp_A1_contingency(comp_idx, 1) = A1_positive;
        comp_A1_contingency(comp_idx, 2) = A1_negative;
    end
    
    [h, p, chi2stat, df] = chi2test_contingency(comp_A1_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    A1_table = array2table(comp_A1_contingency, ...
        'VariableNames', {'A1_positive', 'A1_negative'}, ...
        'RowNames', compartments);
    disp(A1_table);
    
    proportions = comp_A1_contingency(:,1) ./ sum(comp_A1_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A1_positive', 'Prop_A1_negative'}, ...
        'RowNames', compartments);
    disp(prop_table);
end

% POST-HOC TESTS for Compartment (only if significant)
if p_comp < 0.05
    fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
    
    % Adjusted residuals
    fprintf('\nAdjusted Residuals:\n');
    adj_res = calculate_adjusted_residuals(comp_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', compartments);
    disp(adj_res_table);
    
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = {'LESS', 'MORE'};
                direction_idx = (adj_res(i,j) > 0) + 1;
                fprintf('  %s - %s: %.2f (%s than expected)\n', ...
                    compartments{i}, coloc_labels{j}, adj_res(i,j), direction{direction_idx});
            end
        end
    end
    
    % Pairwise tests
    pairwise_proportion_tests(comp_contingency, compartments, coloc_labels);
end

%% Test 4: Area x Compartment interaction on A1 codistribution

disp('========== AREA x COMPARTMENT INTERACTION ON A1 CODISTRIBUTION ==========');

areas = unique(data.Area);
compartments = unique(data.Compartment);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A1 by Area x Compartment ---\n', coloc_labels{coloc_idx});
    
    % Set up column names
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A1_col = 'totalA1VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A1_col = 'totalA1CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A1_col = 'totalA1PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A1_col = 'totalA1CBPVVGAT';
    end
    
    % Build contingency table: rows = area-compartment combinations, cols = [A1+, A1-]
    area_comp_groups = {};
    area_comp_A1_contingency = [];
    
    row_idx = 1;
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            area_comp_data = data(strcmp(data.Area, areas{area_idx}) & ...
                                 strcmp(data.Compartment, compartments{comp_idx}), :);
            
            if height(area_comp_data) > 0
                area_comp_groups{row_idx} = sprintf('%s_%s', areas{area_idx}, compartments{comp_idx});
                
                if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
                    total_puncta = sum(area_comp_data.(total_col) - area_comp_data.(triple_col), 'omitnan');
                    A1_positive = sum(area_comp_data.(A1_col) - area_comp_data.(A1_triple_col), 'omitnan');
                else
                    total_puncta = sum(area_comp_data.(total_col), 'omitnan');
                    A1_positive = sum(area_comp_data.(A1_col), 'omitnan');
                end
                
                A1_negative = total_puncta - A1_positive;
                
                area_comp_A1_contingency(row_idx, 1) = A1_positive;
                area_comp_A1_contingency(row_idx, 2) = A1_negative;
                
                row_idx = row_idx + 1;
            end
        end
    end
    
    % Perform chi-square test
    [h, p, chi2stat, df] = chi2test_contingency(area_comp_A1_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    % Display table
    A1_table = array2table(area_comp_A1_contingency, ...
        'VariableNames', {'A1_positive', 'A1_negative'}, ...
        'RowNames', area_comp_groups');
    disp(A1_table);
    
    % Display proportions
    proportions = area_comp_A1_contingency(:,1) ./ sum(area_comp_A1_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A1_positive', 'Prop_A1_negative'}, ...
        'RowNames', area_comp_groups');
    disp(prop_table);
end

% % POST-HOC TESTS for Area-Compartment (only if significant)
% if p_comp < 0.05
%     fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
% 
%     % Adjusted residuals
%     fprintf('\nAdjusted Residuals:\n');
%     adj_res = calculate_adjusted_residuals(area_comp_contingency);
%     adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups);
%     disp(adj_res_table);
% 
%     fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
%     for i = 1:size(adj_res, 1)
%         for j = 1:size(adj_res, 2)
%             if abs(adj_res(i,j)) > 2
%                 direction = {'LESS', 'MORE'};
%                 direction_idx = (adj_res(i,j) > 0) + 1;
%                 fprintf('  %s - %s: %.2f (%s than expected)\n', ...
%                     area_comp_groups{i}, coloc_labels{j}, adj_res(i,j), direction{direction_idx});
%             end
%         end
%     end
% 
%     % Pairwise tests
%     pairwise_proportion_tests(area_comp_contingency, area_comp_groups, coloc_labels);
% end

% POST-HOC TESTS for Area x Compartment (only if significant)
if p_axc < 0.05
    fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
    
    % Adjusted residuals
    fprintf('\nAdjusted Residuals:\n');
    adj_res = calculate_adjusted_residuals(area_comp_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups);
    disp(adj_res_table);
    
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                if adj_res(i,j) > 0
                    direction = 'MORE';
                else
                    direction = 'LESS';
                end
                fprintf('  %s - %s: %.2f (%s than expected)\n', ...
                    area_comp_groups{i}, coloc_labels{j}, adj_res(i,j), direction);
            end
        end
    end
    
    % Pairwise tests
    pairwise_proportion_tests_interaction(area_comp_contingency, area_comp_groups, ...
        coloc_labels, areas, compartments);
end

%% Test 5: Area x Layer interaction on A1 codistribution

disp('========== AREA x LAYER INTERACTION ON A1 CODISTRIBUTION ==========');

layers = unique(data.Layer);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A1 by Area x Layer ---\n', coloc_labels{coloc_idx});
    
    % Set up column names
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A1_col = 'totalA1VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A1_col = 'totalA1CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A1_col = 'totalA1PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A1_triple_col = 'totalA1CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A1_col = 'totalA1CBPVVGAT';
    end
    
    % Build contingency table: rows = area-layer combinations, cols = [A1+, A1-]
    area_layer_groups = {};
    area_layer_A1_contingency = [];
    
    row_idx = 1;
    for area_idx = 1:length(areas)
        for layer_idx = 1:length(layers)
            area_layer_data = data(strcmp(data.Area, areas{area_idx}) & ...
                                  strcmp(data.Layer, layers{layer_idx}), :);
            
            if height(area_layer_data) > 0
                area_layer_groups{row_idx} = sprintf('%s_%s', areas{area_idx}, layers{layer_idx});
                
                if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
                    total_puncta = sum(area_layer_data.(total_col) - area_layer_data.(triple_col), 'omitnan');
                    A1_positive = sum(area_layer_data.(A1_col) - area_layer_data.(A1_triple_col), 'omitnan');
                else
                    total_puncta = sum(area_layer_data.(total_col), 'omitnan');
                    A1_positive = sum(area_layer_data.(A1_col), 'omitnan');
                end
                
                A1_negative = total_puncta - A1_positive;
                
                area_layer_A1_contingency(row_idx, 1) = A1_positive;
                area_layer_A1_contingency(row_idx, 2) = A1_negative;
                
                row_idx = row_idx + 1;
            end
        end
    end
    
    % Perform chi-square test
    [h, p, chi2stat, df] = chi2test_contingency(area_layer_A1_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    % Display table
    A1_table = array2table(area_layer_A1_contingency, ...
        'VariableNames', {'A1_positive', 'A1_negative'}, ...
        'RowNames', area_layer_groups');
    disp(A1_table);
    
    % Display proportions
    proportions = area_layer_A1_contingency(:,1) ./ sum(area_layer_A1_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A1_positive', 'Prop_A1_negative'}, ...
        'RowNames', area_layer_groups');
    disp(prop_table);
end

% % POST-HOC TESTS Area-Layer (only if significant)
% if p_area < 0.05
%     fprintf('\n=== POST-HOC ANALYSIS ===\n');
% 
%     % 1. Adjusted residuals
%     fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
%     adj_res = calculate_adjusted_residuals(area_layer_contingency);
%     adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups);
%     disp(adj_res_table);
% 
%     % Highlight significant cells
%     fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
%     for i = 1:size(adj_res, 1)
%         for j = 1:size(adj_res, 2)
%             if abs(adj_res(i,j)) > 2
%                 direction = '';
%                 if adj_res(i,j) > 0
%                     direction = 'MORE than expected';
%                 else
%                     direction = 'LESS than expected';
%                 end
%                 fprintf('  %s - %s: %.2f (%s)\n', area_layer_groups{i}, coloc_labels{j}, ...
%                     adj_res(i,j), direction);
%             end
%         end
%     end
% 
%     % 2. Pairwise proportion tests (for area_comp_groups, this is just 2 groups, 
%     % so adjusted residuals are more informative, but including for completeness)
%     if length(area_layer_groups) > 2
%         pairwise_proportion_tests(area_layer_contingency, area_layer_groups, coloc_labels);
%     end
% end

% POST-HOC TESTS for Area x Layer (only if significant)
if p_axl < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(area_layer_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', area_layer_groups{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Structured pairwise tests
    pairwise_proportion_tests_interaction(area_layer_contingency, area_layer_groups, ...
        coloc_labels, areas, layers);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Chi-Square Analysis: A5 Codistribution with VGAT Colocalization Types
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
data = readtable('countsProportions_allData_withA5overlap.csv');

% Filter to just the A5 IHC data
data = data(strcmp(data.IHC, 'A5'),:);


disp('======================================= CHI-SQUARE ANALYSIS: A5 CODISTRIBUTION =======================================');

% For each colocalization type, we'll test whether the proportion of A5+ 
% differs by Area, Layer, and Compartment
% This creates 2x2 (or larger) contingency tables: [A5+, A5-] x [groups]

coloc_types = {'VGATonly', 'CBVGATonly', 'PVVGATonly', 'CBPVVGAT'};
coloc_labels = {'VGAT+CB-PV-', 'CB+VGAT+PV-', 'PV+VGAT+CB-', 'CB+PV+VGAT+'};

%% Test 1: Area effect on A5 codistribution for each colocalization type

disp('========== AREA EFFECT ON A5 CODISTRIBUTION ==========');

areas = unique(data.Area);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A5 by Area ---\n', coloc_labels{coloc_idx});
    
    % Set up column names based on colocalization type
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A5_col = 'totalA5VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A5_col = 'totalA5CBVGAT';
        % Need to subtract triple coloc
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A5_col = 'totalA5PVVGAT';
        % Need to subtract triple coloc
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A5_col = 'totalA5CBPVVGAT';
    end
    
    % Build contingency table: rows = areas, cols = [A5+, A5-]
    area_A5_contingency = zeros(length(areas), 2);
    
    for area_idx = 1:length(areas)
        area_data = data(strcmp(data.Area, areas{area_idx}), :);
        
        if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
            % Subtract triple colocalization
            total_puncta = sum(area_data.(total_col) - area_data.(triple_col), 'omitnan');
            A5_positive = sum(area_data.(A5_col) - area_data.(A5_triple_col), 'omitnan');
        else
            total_puncta = sum(area_data.(total_col), 'omitnan');
            A5_positive = sum(area_data.(A5_col), 'omitnan');
        end
        
        A5_negative = total_puncta - A5_positive;
        
        area_A5_contingency(area_idx, 1) = A5_positive;
        area_A5_contingency(area_idx, 2) = A5_negative;
    end
    
    % Perform chi-square test
    [h, p, chi2stat, df] = chi2test_contingency(area_A5_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    % Display table
    A5_table = array2table(area_A5_contingency, ...
        'VariableNames', {'A5_positive', 'A5_negative'}, ...
        'RowNames', areas);
    disp(A5_table);
    
    % Display proportions
    proportions = area_A5_contingency(:,1) ./ sum(area_A5_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A5_positive', 'Prop_A5_negative'}, ...
        'RowNames', areas);
    disp(prop_table);
end

% POST-HOC TESTS AREA (only if significant)
if p_area < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(area_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', areas);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = '';
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', areas{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Pairwise proportion tests (for Area, this is just 2 groups, 
    % so adjusted residuals are more informative, but including for completeness)
    if length(areas) > 2
        pairwise_proportion_tests(area_contingency, areas, coloc_labels);
    end
end

%% Test 2: Layer effect on A5 codistribution for each colocalization type

disp('========== LAYER EFFECT ON A5 CODISTRIBUTION ==========');

layers = unique(data.Layer);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A5 by Layer ---\n', coloc_labels{coloc_idx});
    
    % Set up column names
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A5_col = 'totalA5VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A5_col = 'totalA5CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A5_col = 'totalA5PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A5_col = 'totalA5CBPVVGAT';
    end
    
    layer_A5_contingency = zeros(length(layers), 2);
    
    for layer_idx = 1:length(layers)
        layer_data = data(strcmp(data.Layer, layers{layer_idx}), :);
        
        if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
            total_puncta = sum(layer_data.(total_col) - layer_data.(triple_col), 'omitnan');
            A5_positive = sum(layer_data.(A5_col) - layer_data.(A5_triple_col), 'omitnan');
        else
            total_puncta = sum(layer_data.(total_col), 'omitnan');
            A5_positive = sum(layer_data.(A5_col), 'omitnan');
        end
        
        A5_negative = total_puncta - A5_positive;
        
        layer_A5_contingency(layer_idx, 1) = A5_positive;
        layer_A5_contingency(layer_idx, 2) = A5_negative;
    end
    
    [h, p, chi2stat, df] = chi2test_contingency(layer_A5_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    A5_table = array2table(layer_A5_contingency, ...
        'VariableNames', {'A5_positive', 'A5_negative'}, ...
        'RowNames', layers);
    disp(A5_table);
    
    proportions = layer_A5_contingency(:,1) ./ sum(layer_A5_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A5_positive', 'Prop_A5_negative'}, ...
        'RowNames', layers);
    disp(prop_table);
end

% POST-HOC TESTS LAYER (only if significant)
if p_area < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(layer_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', areas);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = '';
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', layers{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Pairwise proportion tests (for Layer, this is just 2 groups, 
    % so adjusted residuals are more informative, but including for completeness)
    if length(layers) > 2
        pairwise_proportion_tests(layer_contingency, layers, coloc_labels);
    end
end

%% Test 3: Compartment effect on A5 codistribution for each colocalization type

disp('========== COMPARTMENT EFFECT ON A5 CODISTRIBUTION ==========');

compartments = unique(data.Compartment);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A5 by Compartment ---\n', coloc_labels{coloc_idx});
    
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A5_col = 'totalA5VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A5_col = 'totalA5CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A5_col = 'totalA5PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A5_col = 'totalA5CBPVVGAT';
    end
    
    comp_A5_contingency = zeros(length(compartments), 2);
    
    for comp_idx = 1:length(compartments)
        comp_data = data(strcmp(data.Compartment, compartments{comp_idx}), :);
        
        if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
            total_puncta = sum(comp_data.(total_col) - comp_data.(triple_col), 'omitnan');
            A5_positive = sum(comp_data.(A5_col) - comp_data.(A5_triple_col), 'omitnan');
        else
            total_puncta = sum(comp_data.(total_col), 'omitnan');
            A5_positive = sum(comp_data.(A5_col), 'omitnan');
        end
        
        A5_negative = total_puncta - A5_positive;
        
        comp_A5_contingency(comp_idx, 1) = A5_positive;
        comp_A5_contingency(comp_idx, 2) = A5_negative;
    end
    
    [h, p, chi2stat, df] = chi2test_contingency(comp_A5_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    A5_table = array2table(comp_A5_contingency, ...
        'VariableNames', {'A5_positive', 'A5_negative'}, ...
        'RowNames', compartments);
    disp(A5_table);
    
    proportions = comp_A5_contingency(:,1) ./ sum(comp_A5_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A5_positive', 'Prop_A5_negative'}, ...
        'RowNames', compartments);
    disp(prop_table);
end

% POST-HOC TESTS for Compartment (only if significant)
if p_comp < 0.05
    fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
    
    % Adjusted residuals
    fprintf('\nAdjusted Residuals:\n');
    adj_res = calculate_adjusted_residuals(comp_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', compartments);
    disp(adj_res_table);
    
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                direction = {'LESS', 'MORE'};
                direction_idx = (adj_res(i,j) > 0) + 1;
                fprintf('  %s - %s: %.2f (%s than expected)\n', ...
                    compartments{i}, coloc_labels{j}, adj_res(i,j), direction{direction_idx});
            end
        end
    end
    
    % Pairwise tests
    pairwise_proportion_tests(comp_contingency, compartments, coloc_labels);
end

%% Test 4: Area x Compartment interaction on A5 codistribution

disp('========== AREA x COMPARTMENT INTERACTION ON A5 CODISTRIBUTION ==========');

areas = unique(data.Area);
compartments = unique(data.Compartment);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A5 by Area x Compartment ---\n', coloc_labels{coloc_idx});
    
    % Set up column names
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A5_col = 'totalA5VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A5_col = 'totalA5CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A5_col = 'totalA5PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A5_col = 'totalA5CBPVVGAT';
    end
    
    % Build contingency table: rows = area-compartment combinations, cols = [A5+, A5-]
    area_comp_groups = {};
    area_comp_A5_contingency = [];
    
    row_idx = 1;
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            area_comp_data = data(strcmp(data.Area, areas{area_idx}) & ...
                                 strcmp(data.Compartment, compartments{comp_idx}), :);
            
            if height(area_comp_data) > 0
                area_comp_groups{row_idx} = sprintf('%s_%s', areas{area_idx}, compartments{comp_idx});
                
                if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
                    total_puncta = sum(area_comp_data.(total_col) - area_comp_data.(triple_col), 'omitnan');
                    A5_positive = sum(area_comp_data.(A5_col) - area_comp_data.(A5_triple_col), 'omitnan');
                else
                    total_puncta = sum(area_comp_data.(total_col), 'omitnan');
                    A5_positive = sum(area_comp_data.(A5_col), 'omitnan');
                end
                
                A5_negative = total_puncta - A5_positive;
                
                area_comp_A5_contingency(row_idx, 1) = A5_positive;
                area_comp_A5_contingency(row_idx, 2) = A5_negative;
                
                row_idx = row_idx + 1;
            end
        end
    end
    
    % Perform chi-square test
    [h, p, chi2stat, df] = chi2test_contingency(area_comp_A5_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    % Display table
    A5_table = array2table(area_comp_A5_contingency, ...
        'VariableNames', {'A5_positive', 'A5_negative'}, ...
        'RowNames', area_comp_groups');
    disp(A5_table);
    
    % Display proportions
    proportions = area_comp_A5_contingency(:,1) ./ sum(area_comp_A5_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A5_positive', 'Prop_A5_negative'}, ...
        'RowNames', area_comp_groups');
    disp(prop_table);
end

% % POST-HOC TESTS for Area-Compartment (only if significant)
% if p_comp < 0.05
%     fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
% 
%     % Adjusted residuals
%     fprintf('\nAdjusted Residuals:\n');
%     adj_res = calculate_adjusted_residuals(area_comp_contingency);
%     adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups);
%     disp(adj_res_table);
% 
%     fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
%     for i = 1:size(adj_res, 1)
%         for j = 1:size(adj_res, 2)
%             if abs(adj_res(i,j)) > 2
%                 direction = {'LESS', 'MORE'};
%                 direction_idx = (adj_res(i,j) > 0) + 1;
%                 fprintf('  %s - %s: %.2f (%s than expected)\n', ...
%                     area_comp_groups{i}, coloc_labels{j}, adj_res(i,j), direction{direction_idx});
%             end
%         end
%     end
% 
%     % Pairwise tests
%     pairwise_proportion_tests(area_comp_contingency, area_comp_groups, coloc_labels);
% end

% POST-HOC TESTS for Area x Compartment (only if significant)
if p_axc < 0.05
    fprintf('\n=== POST-HOC ANALYSIS FOR COMPARTMENT ===\n');
    
    % Adjusted residuals
    fprintf('\nAdjusted Residuals:\n');
    adj_res = calculate_adjusted_residuals(area_comp_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_comp_groups);
    disp(adj_res_table);
    
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                if adj_res(i,j) > 0
                    direction = 'MORE';
                else
                    direction = 'LESS';
                end
                fprintf('  %s - %s: %.2f (%s than expected)\n', ...
                    area_comp_groups{i}, coloc_labels{j}, adj_res(i,j), direction);
            end
        end
    end
    
    % Pairwise tests
    pairwise_proportion_tests_interaction(area_comp_contingency, area_comp_groups, ...
        coloc_labels, areas, compartments);
end

%% Test 5: Area x Layer interaction on A5 codistribution

disp('========== AREA x LAYER INTERACTION ON A5 CODISTRIBUTION ==========');

layers = unique(data.Layer);

for coloc_idx = 1:length(coloc_types)
    fprintf('\n--- %s + A5 by Area x Layer ---\n', coloc_labels{coloc_idx});
    
    % Set up column names
    if strcmp(coloc_types{coloc_idx}, 'VGATonly')
        total_col = 'totalVGATonly';
        A5_col = 'totalA5VGATonly';
    elseif strcmp(coloc_types{coloc_idx}, 'CBVGATonly')
        total_col = 'totalCBVGAT';
        A5_col = 'totalA5CBVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
        total_col = 'totalPVVGAT';
        A5_col = 'totalA5PVVGAT';
        triple_col = 'totalCBPVVGAT';
        A5_triple_col = 'totalA5CBPVVGAT';
    elseif strcmp(coloc_types{coloc_idx}, 'CBPVVGAT')
        total_col = 'totalCBPVVGAT';
        A5_col = 'totalA5CBPVVGAT';
    end
    
    % Build contingency table: rows = area-layer combinations, cols = [A5+, A5-]
    area_layer_groups = {};
    area_layer_A5_contingency = [];
    
    row_idx = 1;
    for area_idx = 1:length(areas)
        for layer_idx = 1:length(layers)
            area_layer_data = data(strcmp(data.Area, areas{area_idx}) & ...
                                  strcmp(data.Layer, layers{layer_idx}), :);
            
            if height(area_layer_data) > 0
                area_layer_groups{row_idx} = sprintf('%s_%s', areas{area_idx}, layers{layer_idx});
                
                if strcmp(coloc_types{coloc_idx}, 'CBVGATonly') || strcmp(coloc_types{coloc_idx}, 'PVVGATonly')
                    total_puncta = sum(area_layer_data.(total_col) - area_layer_data.(triple_col), 'omitnan');
                    A5_positive = sum(area_layer_data.(A5_col) - area_layer_data.(A5_triple_col), 'omitnan');
                else
                    total_puncta = sum(area_layer_data.(total_col), 'omitnan');
                    A5_positive = sum(area_layer_data.(A5_col), 'omitnan');
                end
                
                A5_negative = total_puncta - A5_positive;
                
                area_layer_A5_contingency(row_idx, 1) = A5_positive;
                area_layer_A5_contingency(row_idx, 2) = A5_negative;
                
                row_idx = row_idx + 1;
            end
        end
    end
    
    % Perform chi-square test
    [h, p, chi2stat, df] = chi2test_contingency(area_layer_A5_contingency);
    
    fprintf('Chi-square statistic: %.4f\n', chi2stat);
    fprintf('Degrees of freedom: %d\n', df);
    fprintf('p-value: %.6f\n', p);
    if p < 0.001
        fprintf('Result: *** (p < 0.001)\n');
    elseif p < 0.01
        fprintf('Result: ** (p < 0.01)\n');
    elseif p < 0.05
        fprintf('Result: * (p < 0.05)\n');
    else
        fprintf('Result: ns\n');
    end
    
    % Display table
    A5_table = array2table(area_layer_A5_contingency, ...
        'VariableNames', {'A5_positive', 'A5_negative'}, ...
        'RowNames', area_layer_groups');
    disp(A5_table);
    
    % Display proportions
    proportions = area_layer_A5_contingency(:,1) ./ sum(area_layer_A5_contingency, 2);
    prop_table = array2table([proportions, 1-proportions], ...
        'VariableNames', {'Prop_A5_positive', 'Prop_A5_negative'}, ...
        'RowNames', area_layer_groups');
    disp(prop_table);
end

% % POST-HOC TESTS Area-Layer (only if significant)
% if p_area < 0.05
%     fprintf('\n=== POST-HOC ANALYSIS ===\n');
% 
%     % 1. Adjusted residuals
%     fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
%     adj_res = calculate_adjusted_residuals(area_layer_contingency);
%     adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups);
%     disp(adj_res_table);
% 
%     % Highlight significant cells
%     fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
%     for i = 1:size(adj_res, 1)
%         for j = 1:size(adj_res, 2)
%             if abs(adj_res(i,j)) > 2
%                 direction = '';
%                 if adj_res(i,j) > 0
%                     direction = 'MORE than expected';
%                 else
%                     direction = 'LESS than expected';
%                 end
%                 fprintf('  %s - %s: %.2f (%s)\n', area_layer_groups{i}, coloc_labels{j}, ...
%                     adj_res(i,j), direction);
%             end
%         end
%     end
% 
%     % 2. Pairwise proportion tests (for area_comp_groups, this is just 2 groups, 
%     % so adjusted residuals are more informative, but including for completeness)
%     if length(area_layer_groups) > 2
%         pairwise_proportion_tests(area_layer_contingency, area_layer_groups, coloc_labels);
%     end
% end

% POST-HOC TESTS for Area x Layer (only if significant)
if p_axl < 0.05
    fprintf('\n=== POST-HOC ANALYSIS ===\n');
    
    % 1. Adjusted residuals
    fprintf('\nAdjusted Residuals (|value| > 2 indicates significant contribution):\n');
    adj_res = calculate_adjusted_residuals(area_layer_contingency);
    adj_res_table = array2table(adj_res, 'VariableNames', coloc_labels, 'RowNames', area_layer_groups);
    disp(adj_res_table);
    
    % Highlight significant cells
    fprintf('\nSignificant cells (|adjusted residual| > 2):\n');
    for i = 1:size(adj_res, 1)
        for j = 1:size(adj_res, 2)
            if abs(adj_res(i,j)) > 2
                if adj_res(i,j) > 0
                    direction = 'MORE than expected';
                else
                    direction = 'LESS than expected';
                end
                fprintf('  %s - %s: %.2f (%s)\n', area_layer_groups{i}, coloc_labels{j}, ...
                    adj_res(i,j), direction);
            end
        end
    end
    
    % 2. Structured pairwise tests
    pairwise_proportion_tests_interaction(area_layer_contingency, area_layer_groups, ...
        coloc_labels, areas, layers);
end

%% Helper function for chi-square test (same as before)
function [h, p, chi2stat, df] = chi2test_contingency(observed)
    % Chi-square test of independence for contingency table
    % observed: matrix of observed frequencies (rows x columns)
    
    % Calculate expected frequencies
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    grand_total = sum(row_totals);
    
    expected = (row_totals * col_totals) / grand_total;
    
    % Calculate chi-square statistic
    chi2stat = sum(((observed - expected).^2 ./ expected), 'all');
    
    % Degrees of freedom
    df = (size(observed, 1) - 1) * (size(observed, 2) - 1);
    
    % P-value
    p = 1 - chi2cdf(chi2stat, df);
    
    % Hypothesis test result (h=1 means reject null hypothesis)
    h = p < 0.05;
end

% Helper function for calculating adjusted residuals
function adj_residuals = calculate_adjusted_residuals(observed)
    % Calculate adjusted (standardized) residuals for chi-square test
    % Values > |2| indicate significant contribution to chi-square
    % Values > |3| indicate highly significant contribution
    
    row_totals = sum(observed, 2);
    col_totals = sum(observed, 1);
    grand_total = sum(row_totals);
    
    expected = (row_totals * col_totals) / grand_total;
    
    % Calculate adjusted residuals
    adj_residuals = zeros(size(observed));
    for i = 1:size(observed, 1)
        for j = 1:size(observed, 2)
            residual = observed(i,j) - expected(i,j);
            % Standardize by sqrt of expected variance
            adj_residuals(i,j) = residual / sqrt(expected(i,j) * (1 - row_totals(i)/grand_total) * (1 - col_totals(j)/grand_total));
        end
    end
end

% Helper function for pairwise proportion tests with Bonferroni correction
function pairwise_results = pairwise_proportion_tests(contingency, row_names, col_names)
    % Perform pairwise tests between rows for each column category
    % with Bonferroni correction
    
    n_rows = size(contingency, 1);
    n_cols = size(contingency, 2);
    n_comparisons = nchoosek(n_rows, 2) * n_cols;
    alpha_corrected = 0.05 / n_comparisons;
    
    fprintf('\nPairwise comparisons (Bonferroni-corrected α = %.6f):\n', alpha_corrected);
    
    pairwise_results = {};
    result_idx = 1;
    
    for col = 1:n_cols
        fprintf('\n  Category: %s\n', col_names{col});
        
        for i = 1:(n_rows-1)
            for j = (i+1):n_rows
                % Two-proportion z-test
                n1 = sum(contingency(i, :));
                n2 = sum(contingency(j, :));
                p1 = contingency(i, col) / n1;
                p2 = contingency(j, col) / n2;
                
                % Pooled proportion
                p_pooled = (contingency(i, col) + contingency(j, col)) / (n1 + n2);
                
                % Z statistic
                se = sqrt(p_pooled * (1 - p_pooled) * (1/n1 + 1/n2));
                z = (p1 - p2) / se;
                p_value = 2 * (1 - normcdf(abs(z)));
                
                sig_marker = '';
                if p_value < alpha_corrected
                    if p_value < 0.001/n_comparisons
                        sig_marker = '***';
                    elseif p_value < 0.01/n_comparisons
                        sig_marker = '**';
                    else
                        sig_marker = '*';
                    end
                end
                
                fprintf('    %s vs %s: %.3f vs %.3f, z=%.3f, p=%.6f %s\n', ...
                    row_names{i}, row_names{j}, p1, p2, z, p_value, sig_marker);
                
                pairwise_results{result_idx} = struct('row1', row_names{i}, ...
                    'row2', row_names{j}, 'column', col_names{col}, ...
                    'p1', p1, 'p2', p2, 'z', z, 'p', p_value);
                result_idx = result_idx + 1;
            end
        end
    end
end


%% Helper function for structured pairwise comparisons in interaction terms
function pairwise_results = pairwise_proportion_tests_interaction(contingency, row_names, col_names, factor1_levels, factor2_levels)
    % Perform structured pairwise tests:
    % 1. Within each level of factor1, compare across factor2 levels
    % 2. Within each level of factor2, compare across factor1 levels
    % row_names should be in format 'Factor1Level_Factor2Level'
    
    n_cols = size(contingency, 2);
    n_factor1 = length(factor1_levels);
    n_factor2 = length(factor2_levels);
    
    % Calculate number of comparisons
    % Within factor1: for each factor1 level, compare all pairs of factor2 levels
    n_within_factor1 = n_factor1 * nchoosek(n_factor2, 2);
    % Within factor2: for each factor2 level, compare all pairs of factor1 levels
    n_within_factor2 = n_factor2 * nchoosek(n_factor1, 2);
    
    n_comparisons = (n_within_factor1 + n_within_factor2) * n_cols;
    alpha_corrected = 0.05 / n_comparisons;
    
    fprintf('\nStructured pairwise comparisons (Bonferroni-corrected α = %.6f):\n', alpha_corrected);
    fprintf('Total comparisons: %d within-factor1 + %d within-factor2 = %d per category\n', ...
        n_within_factor1, n_within_factor2, n_within_factor1 + n_within_factor2);
    
    pairwise_results = {};
    result_idx = 1;
    
    for col = 1:n_cols
        fprintf('\n  Category: %s\n', col_names{col});
        
        % Part 1: Within each factor1 level, compare factor2 levels
        fprintf('\n    Comparisons within each %s level:\n', 'Factor1');
        for f1 = 1:n_factor1
            % Find all rows that match this factor1 level
            factor1_rows = [];
            factor1_row_names = {};
            for r = 1:length(row_names)
                if startsWith(row_names{r}, [factor1_levels{f1} '_'])
                    factor1_rows(end+1) = r;
                    factor1_row_names{end+1} = row_names{r};
                end
            end
            
            % Compare all pairs within this factor1 level
            for i = 1:(length(factor1_rows)-1)
                for j = (i+1):length(factor1_rows)
                    row_i = factor1_rows(i);
                    row_j = factor1_rows(j);
                    
                    [z, p_value, p1, p2] = compare_two_proportions(contingency, row_i, row_j, col);
                    
                    sig_marker = get_significance_marker(p_value, alpha_corrected, n_comparisons);
                    
                    fprintf('      %s vs %s: %.3f vs %.3f, z=%.3f, p=%.6f %s\n', ...
                        row_names{row_i}, row_names{row_j}, p1, p2, z, p_value, sig_marker);
                    
                    pairwise_results{result_idx} = struct('row1', row_names{row_i}, ...
                        'row2', row_names{row_j}, 'column', col_names{col}, ...
                        'comparison_type', 'within_factor1', ...
                        'p1', p1, 'p2', p2, 'z', z, 'p', p_value);
                    result_idx = result_idx + 1;
                end
            end
        end
        
        % Part 2: Within each factor2 level, compare factor1 levels
        fprintf('\n    Comparisons within each %s level:\n', 'Factor2');
        for f2 = 1:n_factor2
            % Find all rows that match this factor2 level
            factor2_rows = [];
            factor2_row_names = {};
            for r = 1:length(row_names)
                if endsWith(row_names{r}, ['_' factor2_levels{f2}])
                    factor2_rows(end+1) = r;
                    factor2_row_names{end+1} = row_names{r};
                end
            end
            
            % Compare all pairs within this factor2 level
            for i = 1:(length(factor2_rows)-1)
                for j = (i+1):length(factor2_rows)
                    row_i = factor2_rows(i);
                    row_j = factor2_rows(j);
                    
                    [z, p_value, p1, p2] = compare_two_proportions(contingency, row_i, row_j, col);
                    
                    sig_marker = get_significance_marker(p_value, alpha_corrected, n_comparisons);
                    
                    fprintf('      %s vs %s: %.3f vs %.3f, z=%.3f, p=%.6f %s\n', ...
                        row_names{row_i}, row_names{row_j}, p1, p2, z, p_value, sig_marker);
                    
                    pairwise_results{result_idx} = struct('row1', row_names{row_i}, ...
                        'row2', row_names{row_j}, 'column', col_names{col}, ...
                        'comparison_type', 'within_factor2', ...
                        'p1', p1, 'p2', p2, 'z', z, 'p', p_value);
                    result_idx = result_idx + 1;
                end
            end
        end
    end
end

%% Helper function to perform two-proportion z-test
function [z, p_value, p1, p2] = compare_two_proportions(contingency, row_i, row_j, col)
    n1 = sum(contingency(row_i, :));
    n2 = sum(contingency(row_j, :));
    p1 = contingency(row_i, col) / n1;
    p2 = contingency(row_j, col) / n2;
    
    % Pooled proportion
    p_pooled = (contingency(row_i, col) + contingency(row_j, col)) / (n1 + n2);
    
    % Z statistic
    se = sqrt(p_pooled * (1 - p_pooled) * (1/n1 + 1/n2));
    z = (p1 - p2) / se;
    p_value = 2 * (1 - normcdf(abs(z)));
end

%% Helper function for significance markers
function sig_marker = get_significance_marker(p_value, alpha_corrected, n_comparisons)
    sig_marker = '';
    if p_value < alpha_corrected
        if p_value < 0.001/n_comparisons
            sig_marker = '***';
        elseif p_value < 0.01/n_comparisons
            sig_marker = '**';
        else
            sig_marker = '*';
        end
    end
end