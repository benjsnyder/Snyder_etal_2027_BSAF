%% Simplified linear mixed effects modeling script for soma dendrite layer Qupath analysis
% This script will perform area x compartment, area x layer, area x layer
% within compartment, and plotting for soma-dendrite puncta coloc data from
% an analysis performed by Ben Snyder in Fall 2025.

% An additional set of stats, plotting assess the conditional probability
% of A1 being present according to the area, compartment, and puncta (VGAT,
% CBVGAT, PVVGAT, etc).

% You can ctrl+F and replace all 'A1" for 'A1' and vice versa to go between
% IHCs for the analyses involving those markers

% Author: Ben Snyder
% Last edit: 20250924

%%
close all
clc
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Preprocess data from compiled count data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Rework table and create proportions
% countData = readtable("compiledData_A5overlap_20250924.csv");
% countData = readtable("compiledData_A1_withA1overlap.csv");
countData = readtable("combinedData_postA1A5overlap_20250925.xlsx");
countData = countData(~cellfun(@isempty, countData.CellIdentifier), :);

% Load morphology data
morphoData = readtable("combined_morphometry_data_20250911.csv");

%% Create lookup key for morphology data
% Create a composite key from Image and Compartment for efficient lookup
morphoData.LookupKey = strcat(morphoData.CellIdentifier, "_", morphoData.Compartment);

% Create lookup table for surface area
surfaceAreaLookup = containers.Map();
for i = 1:height(morphoData)
    key = morphoData.LookupKey{i};
    surfaceArea = morphoData.Surface_Area_um2(i);
    surfaceAreaLookup(key) = surfaceArea;
end

%% Process count data and calculate densities
cells = unique(countData.CellIdentifier);
cells = cells(~cellfun(@isempty, cells));
numCells = length(cells);

compartments = unique(countData.Compartment);
compartments = compartments(~cellfun(@isempty, compartments));
numCompartments = length(compartments);

IHCs = unique(countData.IHC);
IHCs = IHCs(~cellfun(@isempty, IHCs));
numIHCs = length(IHCs);

% Initialize results table
densityTable = table();
missingMorphoCount = 0;
matchedCount = 0;

fprintf('Processing count data and calculating densities...\n');

for IHCindex = 1:numIHCs
    currentIHC = IHCs{IHCindex};
    currentIHCTable = countData(strcmp(countData.IHC, currentIHC), :);
    
    for compartmentIndex = 1:numCompartments
        currentCompartment = compartments{compartmentIndex};
        currentCompartmentTable = currentIHCTable(strcmp(currentIHCTable.Compartment, currentCompartment), :);
        
        for cellIndex = 1:numCells
            currentCell = cells{cellIndex};
            
            if any(ismember(currentCompartmentTable.CellIdentifier, currentCell))
                currentCellTable = currentCompartmentTable(strcmp(currentCompartmentTable.CellIdentifier, currentCell), :);
                
                % Get the image name for this cell/compartment combination
                if ~isempty(currentCellTable.CellIdentifier)
                    imageName = currentCellTable.CellIdentifier{1}; % Take first entry
                    
                    % Create lookup key for morphology data
                    morphoKey = strcat(imageName, "_", currentCompartment);
                    
                    % Check if morphology data exists
                    if surfaceAreaLookup.isKey(morphoKey)
                        surfaceArea = surfaceAreaLookup(morphoKey);
                        matchedCount = matchedCount + 1;
                        
                        % Calculate total counts for each label type
                        totalVGAT = sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "VGAT")));
                        totalCBVGAT = sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "CBVGAT")));
                        totalPVVGAT = sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "PVVGAT")));
                        totalCBPVVGAT = sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "CBPVVGAT")));
                        totalVGATonly = totalVGAT - (totalCBVGAT + totalPVVGAT - totalCBPVVGAT);

                        totalA1VGATonly = sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "A1_VGAT")));
                        totalA1CBPVVGAT = sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "A1_CBPVVGAT")));
                        totalA1CBVGAT = totalA1CBPVVGAT + sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "A1_CBVGAT")));
                        totalA1PVVGAT = totalA1CBPVVGAT + sum(currentCellTable.NumPoints(strcmp(currentCellTable.Label, "A1_PVVGAT")));
                        totalA1VGAT = (totalA1VGATonly + totalA1CBVGAT + totalA1PVVGAT + totalA1CBPVVGAT);

                        % Calculate densities (puncta per μm²)
                        VGATDensity = totalVGAT / surfaceArea;
                        VGATonlyDensity = totalVGATonly / surfaceArea;
                        CBVGATDensity = totalCBVGAT / surfaceArea;
                        PVVGATDensity = totalPVVGAT / surfaceArea;
                        CBPVVGATDensity = totalCBPVVGAT / surfaceArea;
                        
                        % Calculate densities (puncta per μm²)                        
                        A1VGATDensity = totalA1VGAT / surfaceArea;
                        A1VGATonlyDensity = totalA1VGATonly / surfaceArea;
                        A1CBVGATDensity = totalA1CBVGAT / surfaceArea;
                        A1PVVGATDensity = totalA1PVVGAT / surfaceArea;
                        A1CBPVVGATDensity = totalA1CBPVVGAT / surfaceArea;
                        
                        % Calculate proportions (same as before)
                        VGATonlyOverVGAT = totalVGATonly / totalVGAT;
                        CBVGAToverVGAT = totalCBVGAT / totalVGAT;
                        PVVGAToverVGAT = totalPVVGAT / totalVGAT;
                        CBPVVGAToverVGAT = totalCBPVVGAT / totalVGAT;
                        CBVGATandPVVGAToverVGAT = (totalCBVGAT + totalPVVGAT - totalCBPVVGAT) / totalVGAT;
                        
                        % Create temporary row for this cell/compartment
                        tempRow = table();
                        tempRow.Case = currentCellTable.Case(1);
                        tempRow.Area = currentCellTable.Area(1);
                        tempRow.CellID = {currentCell};
                        tempRow.Layer = currentCellTable.Layer(1);
                        tempRow.Compartment = currentCellTable.Compartment(1);
                        tempRow.IHC = currentCellTable.IHC(1);
                        tempRow.Image = {imageName};
                        
                        % Morphological data
                        tempRow.SurfaceArea_um2 = surfaceArea;
                        
                        % Raw counts
                        tempRow.totalVGAT = totalVGAT;
                        tempRow.totalCBVGAT = totalCBVGAT;
                        tempRow.totalPVVGAT = totalPVVGAT;
                        tempRow.totalCBPVVGAT = totalCBPVVGAT;
                        tempRow.totalVGATonly = totalVGATonly;

                        tempRow.totalA1VGAT = totalA1VGAT;
                        tempRow.totalA1VGATonly = totalA1VGATonly;
                        tempRow.totalA1CBVGAT = totalA1CBVGAT;
                        tempRow.totalA1PVVGAT = totalA1PVVGAT;
                        tempRow.totalA1CBPVVGAT = totalA1CBPVVGAT;

                        % Densities (puncta/μm²)
                        tempRow.VGATDensity = VGATDensity;
                        tempRow.VGATonlyDensity = VGATonlyDensity;
                        tempRow.CBVGATDensity = CBVGATDensity;
                        tempRow.PVVGATDensity = PVVGATDensity;
                        tempRow.CBPVVGATDensity = CBPVVGATDensity;
                                                
                        tempRow.A1VGATDensity = A1VGATDensity;
                        tempRow.A1VGATonlyDensity = A1VGATonlyDensity;
                        tempRow.A1CBVGATDensity = A1CBVGATDensity;
                        tempRow.A1PVVGATDensity = A1PVVGATDensity;
                        tempRow.A1CBPVVGATDensity = A1CBPVVGATDensity;
                        
                        % Proportions
                        tempRow.VGATonlyOverVGAT = VGATonlyOverVGAT; 
                        tempRow.CBVGAToverVGAT = CBVGAToverVGAT;
                        tempRow.PVVGAToverVGAT = PVVGAToverVGAT;
                        tempRow.CBPVVGAToverVGAT = CBPVVGAToverVGAT;
                        tempRow.CBVGATandPVVGAToverVGAT = CBVGATandPVVGAToverVGAT;
                        
                        tempRow.A1VGATonlyprop = totalA1VGATonly/totalVGATonly;
                        tempRow.A1CBVGATprop = totalA1CBVGAT/totalCBVGAT;
                        tempRow.A1PVVGATprop = totalA1PVVGAT/totalPVVGAT;
                        tempRow.A1CBPVVGATprop = totalA1CBPVVGAT/totalCBPVVGAT;
                        tempRow.A1VGATprop = totalA1VGAT/totalVGAT;

                        % Append to main table
                        densityTable = [densityTable; tempRow];
                        
                    else
                        missingMorphoCount = missingMorphoCount + 1;
                        fprintf('Warning: No morphology data found for %s\n', morphoKey);
                    end
                else
                    fprintf('Warning: No image name found for cell %s, compartment %s\n', currentCell, currentCompartment);
                end
            end
        end
    end
end

fprintf('Registration complete:\n');
fprintf('  Matched entries: %d\n', matchedCount);
fprintf('  Missing morphology data: %d\n', missingMorphoCount);

%% Save density data
writetable(densityTable, 'countsProportions_allData_noA1A5overlap.csv');
% writetable(densityTable, 'countsProportions_allData_withA1overlap.csv');
% writetable(densityTable, 'countsProportions_allData_withA5overlap.csv');

% fprintf('Density data saved to countsProportions_allData_noA1A5overlap.csv\n');


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Perform LME models
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% data = readtable('countsProportionsDensities_A1_A5.csv');

% % For no A1 or A5 analysis
% data = readtable('countsProportions_allData_noA1A5overlap.csv');

% % For A1 analysis
% data = readtable('countsProportions_allData_withA1overlap.csv');


% For A5 analysis
data = readtable('countsProportions_allData_withA5overlap.csv');

%%
VarNames = data.Properties.VariableNames;

responseVars = VarNames(:,14:end);

% responseVars = responseVars(:,5:9); % just colocs density no A1
% responseVars = responseVars(:,1:4); % just A1 colocs raw counts
% responseVars = responseVars(:,10:13); % just A1 colocs densities

% Filter to keep only terms containing 'Density'
responseVars = responseVars(contains(responseVars, 'Density'));

% % For A1 analysis
% responseVars = responseVars(contains(responseVars, 'A1'));

% For A5 analysis
responseVars = responseVars(contains(responseVars, 'A5'));


%% Area x compartment
disp('======================================= AREA X COMPARTMENT LME Model: =======================================')
for i = 1:size(responseVars,2)
    testVar = responseVars{i};
    % Model 3: Test specific interaction
    lme = fitlme(data, strcat(testVar, ' ~ Area*Compartment + (1|Case) + (1|IHC) + (1|CellID)'))
    anova(lme)
    
    % post hoc comparisons with coefTest
    
    % Between compartment comparisons (marginal means, averaged across areas)
    compartment_comparisons = {'proximalVSdistal', 'somaVSdistal', 'somaVSproximal'};
    % These test the main effect of compartment by averaging over areas
    H_proximalVSdistal = [0 0 1 0 0.5 0]; % proximal - distal (averaged over areas)
    H_somaVSdistal = [0 0 0 1 0 0.5];     % soma - distal (averaged over areas)
    H_somaVSproximal = [0 0 -1 1 -0.5 0.5]; % soma - proximal (averaged over areas)
    
    H_comp_matrices = {H_proximalVSdistal, H_somaVSdistal, H_somaVSproximal};
    p_values_comp = zeros(3,1);
    F_values_comp = zeros(3,1);
    r_values_comp = zeros(3,1);
    for j = 1:3
        [p_values_comp(j), F_values_comp(j), r_values_comp(j)] = coefTest(lme, H_comp_matrices{j});
    end
    % Apply FDR correction
    p_fdr_comp = mafdr(p_values_comp, 'BHFDR', true);
    % Display results
    results_comp = table(compartment_comparisons', p_values_comp, p_fdr_comp, F_values_comp, r_values_comp, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Between compartment comparisons (marginal means, averaged across areas): ');
    disp(results_comp)


    % Between area within compartment
    compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
    H_distal = [0 1 0 0 0 0]; % Distal
    H_proximal = [0 1 0 0 1 0]; % Proximal
    H_soma = [0 1 0 0 0 1]; % Soma
    p_values = zeros(3,1);
    F_values = zeros(3,1);
    r_values = zeros(3,1);
    [p_values(1), F_values(1), r_values(1)] = coefTest(lme, H_distal);
    [p_values(2), F_values(2), r_values(2)] = coefTest(lme, H_proximal);
    [p_values(3), F_values(3), r_values(3)] = coefTest(lme, H_soma);
    % Apply FDR correction
    p_fdr = mafdr(p_values, 'BHFDR', true);
    % Display results
    results = table(compartments', p_values, p_fdr, F_values, r_values, ...
        'VariableNames', {'Compartment', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Between area within compartment posthoc comparison results: ');
    disp(results)
    
    
    % Within area between compartment
    comparisons = {'A24c_somaVSproximal', 'A24c_proximalVSdistal', 'A24c_somaVSdistal',...
        'vA46_somaVSproximal', 'vA46_proximalVSdistal', 'vA46_somaVSdistal'};
    % A24c comparisons
    H_A24c_somaVSproximal = [0 0 -1 1 0 0];
    H_A24c_proximalVSdistal = [0 0 1 0 0 0];
    H_A24c_somaVSdistal = [0 0 0 1 0 0];
    % vA46 comparisons
    H_vA46_somaVSproximal = [0 0 -1 1 -1 1];
    H_vA46_proximalVSdistal = [0 0 1 0 1 0];
    H_vA46_somaVSdistal = [0 0 0 1 0 1];
    % Store all contrast matrices
    H_matrices = {H_A24c_proximalVSdistal, H_A24c_somaVSdistal, H_A24c_somaVSproximal, ...
        H_vA46_proximalVSdistal, H_vA46_somaVSdistal, H_vA46_somaVSproximal};
    p_values = zeros(6,1);
    F_values = zeros(6,1);
    r_values = zeros(6,1);
    for j = 1:6
        [p_values(j), F_values(j), r_values(j)] = coefTest(lme, H_matrices{j});
    end
    % Apply FDR correction
    p_fdr = mafdr(p_values, 'BHFDR', true);
    % Display results
    results = table(comparisons', p_values, p_fdr, F_values, r_values, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Within area between compartment posthoc comparison results: ');
    disp(results)
    
    
end




%% Area layer

% no compartment separation 
disp('======================================= AREA-LAYER simplified LME model for ENTIRE CELL: =======================================');

for i = 1:size(responseVars,2)
    testVar = responseVars{i};
    lme = fitlme(data, strcat(testVar, ' ~ Area*Layer + (1|Case) + (1|IHC) + (1|CellID)'))
    
    anova(lme) 

    % Area x Layer posthoc comparisons
    % Between area within each layer
    between_area_comparisons = {'Supra_vA46vsA24c', 'Infra_vA46vsA24c'};
    % Between area in supragranular layers: vA46 vs A24c
    H_supra_vA46vsA24c = [0 1 0 0];  % Area_vA46 coefficient only
    % Between area in infragranular layers: vA46 vs A24c  
    H_infra_vA46vsA24c = [0 1 0 1];  % Area_vA46 + Area_vA46:Layer_Infra
    % Within area between layers
    within_area_comparisons = {'A24c_InfraVSSupra', 'vA46_InfraVSSupra'};
    % A24c: Infragranular vs Supragranular
    H_A24c_InfraVSSupra = [0 0 1 0];  % Layer_Infra coefficient
    % vA46: Infragranular vs Supragranular
    H_vA46_InfraVSSupra = [0 0 1 1];  % Layer_Infra + Area_vA46:Layer_Infra

    % Store all contrast matrices
    H_matrices_between_area = {H_supra_vA46vsA24c, H_infra_vA46vsA24c};
    H_matrices_within_area = {H_A24c_InfraVSSupra, H_vA46_InfraVSSupra};
    
    % Run between-area comparisons
    p_values_between = zeros(2,1);
    F_values_between = zeros(2,1);
    r_values_between = zeros(2,1);
    
    for i = 1:2
        [p_values_between(i), F_values_between(i), r_values_between(i)] = coefTest(lme, H_matrices_between_area{i});
    end
    
    % Run within-area comparisons
    p_values_within = zeros(2,1);
    F_values_within = zeros(2,1);
    r_values_within = zeros(2,1);
    
    for i = 1:2
        [p_values_within(i), F_values_within(i), r_values_within(i)] = coefTest(lme, H_matrices_within_area{i});
    end
    
    % Apply FDR correction to all comparisons combined
    all_p_values = [p_values_between; p_values_within];
    p_fdr_all = mafdr(all_p_values, 'BHFDR', true);
    
    % Split corrected p-values back
    p_fdr_between = p_fdr_all(1:2);
    p_fdr_within = p_fdr_all(3:4);
    
    % Display between-area results
    results_between = table(between_area_comparisons', p_values_between, p_fdr_between, F_values_between, r_values_between, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Between area within layer posthoc comparison results: ');
    disp(results_between)
    
    % Display within-area results
    results_within = table(within_area_comparisons', p_values_within, p_fdr_within, F_values_within, r_values_within, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Within area between layer posthoc comparison results: ');
    disp(results_within)
end

%% Area x Layer within compartment

distalData = data(strcmp(data.Compartment, 'distalDendrite'),:);
proximalData = data(strcmp(data.Compartment, 'proximalDendrite'),:);
somaData = data(strcmp(data.Compartment, 'soma'),:);

% soma 
disp('======================================= AREA-LAYER simplified LME model for SOMA: =======================================');

for i = 1:size(responseVars,2)
    testVar = responseVars{i};
    lme = fitlme(somaData, strcat(testVar, ' ~ Area*Layer + (1|Case) + (1|IHC) + (1|CellID)'))
    
    anova(lme) 

    % Area x Layer posthoc comparisons
    % Between area within each layer
    between_area_comparisons = {'Supra_vA46vsA24c', 'Infra_vA46vsA24c'};
    % Between area in supragranular layers: vA46 vs A24c
    H_supra_vA46vsA24c = [0 1 0 0];  % Area_vA46 coefficient only
    % Between area in infragranular layers: vA46 vs A24c  
    H_infra_vA46vsA24c = [0 1 0 1];  % Area_vA46 + Area_vA46:Layer_Infra
    % Within area between layers
    within_area_comparisons = {'A24c_InfraVSSupra', 'vA46_InfraVSSupra'};
    % A24c: Infragranular vs Supragranular
    H_A24c_InfraVSSupra = [0 0 1 0];  % Layer_Infra coefficient
    % vA46: Infragranular vs Supragranular
    H_vA46_InfraVSSupra = [0 0 1 1];  % Layer_Infra + Area_vA46:Layer_Infra

    % Store all contrast matrices
    H_matrices_between_area = {H_supra_vA46vsA24c, H_infra_vA46vsA24c};
    H_matrices_within_area = {H_A24c_InfraVSSupra, H_vA46_InfraVSSupra};
    
    % Run between-area comparisons
    p_values_between = zeros(2,1);
    F_values_between = zeros(2,1);
    r_values_between = zeros(2,1);
    
    for i = 1:2
        [p_values_between(i), F_values_between(i), r_values_between(i)] = coefTest(lme, H_matrices_between_area{i});
    end
    
    % Run within-area comparisons
    p_values_within = zeros(2,1);
    F_values_within = zeros(2,1);
    r_values_within = zeros(2,1);
    
    for i = 1:2
        [p_values_within(i), F_values_within(i), r_values_within(i)] = coefTest(lme, H_matrices_within_area{i});
    end
    
    % Apply FDR correction to all comparisons combined
    all_p_values = [p_values_between; p_values_within];
    p_fdr_all = mafdr(all_p_values, 'BHFDR', true);
    
    % Split corrected p-values back
    p_fdr_between = p_fdr_all(1:2);
    p_fdr_within = p_fdr_all(3:4);
    
    % Display between-area results
    results_between = table(between_area_comparisons', p_values_between, p_fdr_between, F_values_between, r_values_between, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Between area within layer posthoc comparison results: ');
    disp(results_between)
    
    % Display within-area results
    results_within = table(within_area_comparisons', p_values_within, p_fdr_within, F_values_within, r_values_within, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Within area between layer posthoc comparison results: ');
    disp(results_within)
end

% proximal dendrite 
disp('======================================= AREA-LAYER simplified LME model for PROXIMAL DENDRITE: =======================================');

for i = 1:size(responseVars,2)
    testVar = responseVars{i};
    lme = fitlme(proximalData, strcat(testVar, ' ~ Area*Layer + (1|Case) + (1|IHC) + (1|CellID)'))
    % Area x Layer posthoc comparisons
    % Between area within each layer
    between_area_comparisons = {'Supra_vA46vsA24c', 'Infra_vA46vsA24c'};
    % Between area in supragranular layers: vA46 vs A24c
    H_supra_vA46vsA24c = [0 1 0 0];  % Area_vA46 coefficient only
    % Between area in infragranular layers: vA46 vs A24c  
    H_infra_vA46vsA24c = [0 1 0 1];  % Area_vA46 + Area_vA46:Layer_Infra
    % Within area between layers
    within_area_comparisons = {'A24c_InfraVSSupra', 'vA46_InfraVSSupra'};
    % A24c: Infragranular vs Supragranular
    H_A24c_InfraVSSupra = [0 0 1 0];  % Layer_Infra coefficient
    % vA46: Infragranular vs Supragranular
    H_vA46_InfraVSSupra = [0 0 1 1];  % Layer_Infra + Area_vA46:Layer_Infra

    % Store all contrast matrices
    H_matrices_between_area = {H_supra_vA46vsA24c, H_infra_vA46vsA24c};
    H_matrices_within_area = {H_A24c_InfraVSSupra, H_vA46_InfraVSSupra};
    
    % Run between-area comparisons
    p_values_between = zeros(2,1);
    F_values_between = zeros(2,1);
    r_values_between = zeros(2,1);
    
    for i = 1:2
        [p_values_between(i), F_values_between(i), r_values_between(i)] = coefTest(lme, H_matrices_between_area{i});
    end
    
    % Run within-area comparisons
    p_values_within = zeros(2,1);
    F_values_within = zeros(2,1);
    r_values_within = zeros(2,1);
    
    for i = 1:2
        [p_values_within(i), F_values_within(i), r_values_within(i)] = coefTest(lme, H_matrices_within_area{i});
    end
    
    % Apply FDR correction to all comparisons combined
    all_p_values = [p_values_between; p_values_within];
    p_fdr_all = mafdr(all_p_values, 'BHFDR', true);
    
    % Split corrected p-values back
    p_fdr_between = p_fdr_all(1:2);
    p_fdr_within = p_fdr_all(3:4);
    
    % Display between-area results
    results_between = table(between_area_comparisons', p_values_between, p_fdr_between, F_values_between, r_values_between, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Between area within layer posthoc comparison results: ');
    disp(results_between)
    
    % Display within-area results
    results_within = table(within_area_comparisons', p_values_within, p_fdr_within, F_values_within, r_values_within, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Within area between layer posthoc comparison results: ');
    disp(results_within)
end

% distal dendrite 
disp('======================================= AREA-LAYER simplified LME model for DISTAL DENDRITE: =======================================');

for i = 1:size(responseVars,2)
    testVar = responseVars{i};
    lme = fitlme(distalData, strcat(testVar, ' ~ Area*Layer + (1|Case) + (1|IHC) + (1|CellID)'))
    % Area x Layer posthoc comparisons
    % Between area within each layer
    between_area_comparisons = {'Supra_vA46vsA24c', 'Infra_vA46vsA24c'};
    % Between area in supragranular layers: vA46 vs A24c
    H_supra_vA46vsA24c = [0 1 0 0];  % Area_vA46 coefficient only
    % Between area in infragranular layers: vA46 vs A24c  
    H_infra_vA46vsA24c = [0 1 0 1];  % Area_vA46 + Area_vA46:Layer_Infra
    % Within area between layers
    within_area_comparisons = {'A24c_InfraVSSupra', 'vA46_InfraVSSupra'};
    % A24c: Infragranular vs Supragranular
    H_A24c_InfraVSSupra = [0 0 1 0];  % Layer_Infra coefficient
    % vA46: Infragranular vs Supragranular
    H_vA46_InfraVSSupra = [0 0 1 1];  % Layer_Infra + Area_vA46:Layer_Infra

    % Store all contrast matrices
    H_matrices_between_area = {H_supra_vA46vsA24c, H_infra_vA46vsA24c};
    H_matrices_within_area = {H_A24c_InfraVSSupra, H_vA46_InfraVSSupra};
    
    % Run between-area comparisons
    p_values_between = zeros(2,1);
    F_values_between = zeros(2,1);
    r_values_between = zeros(2,1);
    
    for i = 1:2
        [p_values_between(i), F_values_between(i), r_values_between(i)] = coefTest(lme, H_matrices_between_area{i});
    end
    
    % Run within-area comparisons
    p_values_within = zeros(2,1);
    F_values_within = zeros(2,1);
    r_values_within = zeros(2,1);
    
    for i = 1:2
        [p_values_within(i), F_values_within(i), r_values_within(i)] = coefTest(lme, H_matrices_within_area{i});
    end
    
    % Apply FDR correction to all comparisons combined
    all_p_values = [p_values_between; p_values_within];
    p_fdr_all = mafdr(all_p_values, 'BHFDR', true);
    
    % Split corrected p-values back
    p_fdr_between = p_fdr_all(1:2);
    p_fdr_within = p_fdr_all(3:4);
    
    % Display between-area results
    results_between = table(between_area_comparisons', p_values_between, p_fdr_between, F_values_between, r_values_between, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Between area within layer posthoc comparison results: ');
    disp(results_between)
    
    % Display within-area results
    results_within = table(within_area_comparisons', p_values_within, p_fdr_within, F_values_within, r_values_within, ...
        'VariableNames', {'Comparison', 'p_raw', 'p_FDR_BH', 'F', 'dF'});
    disp('Within area between layer posthoc comparison results: ');
    disp(results_within)
end
















%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plotting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Overall density, proportion data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Box plots with scatter for Area x Compartment

% Define variables and labels
density_vars = {'VGATDensity', 'CBVGATDensity', 'PVVGATDensity', 'CBPVVGATDensity', 'VGATonlyDensity'};
density_labels = {'Total VGAT+', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+', 'VGAT+CB-PV-'};
areas = {'A24c', 'vA46'};
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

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
    
    % % Create boxplot
    % h = boxplot(plot_data, group_labels, 'Colors', 'k', 'Symbol', '');
    % hold on;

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
    
    % % Overlay scatter points
    % unique_groups = unique(group_labels, 'stable');
    % for i = 1:length(unique_groups)
    %     group_idx = strcmp(group_labels, unique_groups{i});
    %     group_data = plot_data(group_idx);
    %     group_color = colors(find(group_idx, 1), :);
    % 
    %     % Add jitter to x-position
    %     x_pos = i + 0.1 * (rand(sum(group_idx), 1) - 0.5);
    %     scatter(x_pos, group_data, 30, group_color, 'filled', 'MarkerFaceAlpha', 0.6);
    % end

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
    % grid on;
    % grid('minor');
    
    % Set consistent y-axis limits if needed
    ylim([0, max(plot_data) * 1.1]);
end

% sgtitle('VGAT Density by Area and Compartment', 'FontSize', 10, 'FontWeight', 'bold');


saveas(gcf, 'VGAT_Colocalization_Layer_BoxScatter_areaXcompartment.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_BoxScatter_areaXcompartment.eps','Resolution',300,'ContentType','vector');



%% Box plots with scatter for Area x Layer

% Create figure for Area x Layer
figure('Position', [100, 100, 1500, 1000]);

layers = {'Supra', 'Infra'};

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
    
    % % Create boxplot
    % h = boxplot(plot_data, group_labels, 'Colors', 'k', 'Symbol', '');
    % hold on;
    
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
    

    % % Overlay scatter points
    % unique_groups = unique(group_labels, 'stable');
    % for i = 1:length(unique_groups)
    %     group_idx = strcmp(group_labels, unique_groups{i});
    %     group_data = plot_data(group_idx);
    %     group_color = colors(find(group_idx, 1), :);
    % 
    %     % Add jitter to x-position
    %     x_pos = i + 0.1 * (rand(sum(group_idx), 1) - 0.5);
    %     scatter(x_pos, group_data, 30, group_color, 'filled', 'MarkerFaceAlpha', 0.6);
    % end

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
    % grid on;
    % grid('minor');
    
    % Set consistent y-axis limits if needed
    ylim([0, max(plot_data) * 1.1]);
end

% sgtitle('VGAT Density by Area and Layer', 'FontSize', 16, 'FontWeight', 'bold');

% Set figure backgrounds to white
set(gcf, 'Color', 'white');

saveas(gcf, 'VGAT_Colocalization_Layer_BoxScatter_areaXlayer.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_BoxScatter_areaXlayer.eps','Resolution',300,'ContentType','vector');


%% Standardized y scale for box plots

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Overall density, proportion data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Box plots with scatter for Area x Compartment

% Define variables and labels
density_vars = {'VGATDensity', 'CBVGATDensity', 'PVVGATDensity', 'CBPVVGATDensity', 'VGATonlyDensity'};
density_labels = {'Total VGAT+', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+', 'VGAT+CB-PV-'};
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

saveas(gcf, 'VGAT_Colocalization_Layer_BoxScatter_areaXcompartment_standardYScale.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_BoxScatter_areaXcompartment_standardYScale.eps','Resolution',300,'ContentType','vector');



%% Box plots with scatter for Area x Layer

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

saveas(gcf, 'VGAT_Colocalization_Layer_BoxScatter_areaXlayer_standardYScale.png', 'png');
% exportgraphics(gcf,'VGAT_Colocalization_BoxScatter_areaXlayer_standardYScale.eps','Resolution',300,'ContentType','vector');
exportgraphics(gcf, fullfile(outputDir,'VGAT_Colocalization_BoxScatter_areaXlayer_standardYScale.eps'), ...
                   'Resolution', 300, 'ContentType', 'vector');



%% Plot data according to area and compartment -- pie and stacked bar charts for proportion

% Pie charts
% Define areas and compartments
areas = {'A24c', 'vA46'};
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Create figure
figure('Position', [100, 100, 1200, 800]);

% Calculate proportions for each area-compartment combination
subplot_counter = 1;

for comp_idx = 1:length(compartments)
    for area_idx = 1:length(areas)
        
        % Filter data for current area and compartment
        current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                          strcmp(data.Compartment, compartments{comp_idx}), :);
        
        % Calculate mean proportions
        cb_vgat_prop = mean(current_data.CBVGAToverVGAT, 'omitnan');
        pv_vgat_prop = mean(current_data.PVVGAToverVGAT, 'omitnan');
        cb_pv_vgat_prop = mean(current_data.CBPVVGAToverVGAT, 'omitnan');
        
        % Calculate VGAT+CB-PV- proportion (total - all colocalizations)
        vgat_only_prop = 1 - (cb_vgat_prop + pv_vgat_prop - cb_pv_vgat_prop);
        
        % Organize data for pie chart
        pie_data = [cb_vgat_prop - cb_pv_vgat_prop, ... % CB+VGAT+ only
                    pv_vgat_prop - cb_pv_vgat_prop, ... % PV+VGAT+ only  
                    cb_pv_vgat_prop, ...                % CB+PV+VGAT+
                    vgat_only_prop];                    % VGAT+CB-PV-
        
        pie_labels = {'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+', 'VGAT+CB-PV-'};
        
        % Define colors for pie slices
        base_color = area_colors{area_idx};
        pie_colors = [base_color * 0.5;      % Darker for CB+VGAT+
                      base_color * 1.0;      % Base color for PV+VGAT+
                      base_color * 0.1;      % Darkest for triple colocalization
                      [0.8 0.8 0.8]];    % Lighter for VGAT only
        
        % Create subplot
        subplot(3, 2, subplot_counter);
        
        % Create pie chart
        p = pie(pie_data);
        
        % Color the pie slices
        for i = 1:2:length(p)
            slice_idx = (i+1)/2;
            p(i).FaceColor = pie_colors(slice_idx, :);
            p(i).EdgeColor = 'white';
            p(i).LineWidth = 1;
        end
        
        % Add title
        compartment_name = strrep(compartments{comp_idx}, 'Dendrite', ' Dendrite');
        title_str = sprintf('%s %s', areas{area_idx}, compartment_name);
        title(title_str, 'FontSize', 12, 'FontWeight', 'bold');
        
        % Add legend only for the first subplot
        if subplot_counter == 1
            legend(pie_labels, 'Location', 'eastoutside', 'FontSize', 10);
        end
        
        subplot_counter = subplot_counter + 1;
    end
end

% Add overall figure title
sgtitle('VGAT apposition Colocalization Patterns by Area and Compartment', ...
        'FontSize', 16, 'FontWeight', 'bold');

% Adjust subplot spacing
set(gcf, 'Color', 'white');

% Optional: Save figure
saveas(gcf, 'VGAT_Colocalization_Pie_Charts_areaXcompartment.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_Pie_Charts_areaXcompartment.eps','Resolution',300,'ContentType','vector');
% saveas(gcf, 'VGAT_Colocalization_Pie_Charts.fig', 'fig');



% Stacked Bar Charts for Area x Compartment

% Define areas and compartments
areas = {'A24c', 'vA46'};
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Create figure
figure('Position', [100, 100, 1000, 600]);

% Prepare data for stacked bar chart
bar_data = [];
x_labels = {};

for area_idx = 1:length(areas)
    for comp_idx = 1:length(compartments)
        % Filter data for current area and compartment
        current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                          strcmp(data.Compartment, compartments{comp_idx}), :);
        
        % Calculate mean proportions
        cb_vgat_prop = mean(current_data.CBVGAToverVGAT, 'omitnan');
        pv_vgat_prop = mean(current_data.PVVGAToverVGAT, 'omitnan');
        cb_pv_vgat_prop = mean(current_data.CBPVVGAToverVGAT, 'omitnan');
        
        % Calculate VGAT+CB-PV- proportion (total - all colocalizations)
        vgat_only_prop = 1 - (cb_vgat_prop + pv_vgat_prop - cb_pv_vgat_prop);
        
        % Organize data for stacked bar
        stack_data = [cb_vgat_prop - cb_pv_vgat_prop, ... % CB+VGAT+ only
                      pv_vgat_prop - cb_pv_vgat_prop, ... % PV+VGAT+ only  
                      cb_pv_vgat_prop, ...                % CB+PV+VGAT+
                      vgat_only_prop];                    % VGAT+CB-PV-
        
        bar_data = [bar_data; stack_data];
        
        % Create x-axis labels
        comp_short = compartments{comp_idx};
        if contains(comp_short, 'distal')
            comp_short = 'Distal';
        elseif contains(comp_short, 'proximal')
            comp_short = 'Proximal';
        else
            comp_short = 'Soma';
        end
        
        x_labels{end+1} = sprintf('%s %s', areas{area_idx}, comp_short);
    end
end

% Create stacked bar chart
h = bar(bar_data, 'stacked', 'BarWidth', 0.8);

% Define colors for each stack component
stack_colors = [0.2 0.5 0.2;    % Dark green for CB+VGAT+
                0.8 0.2 0.2;    % Red for PV+VGAT+
                0.4 0.2 0.8;    % Purple for CB+PV+VGAT+
                0.8 0.8 0.8];   % Light gray for VGAT+CB-PV-

% Color each stack component
for i = 1:length(h)
    h(i).FaceColor = stack_colors(i, :);
    h(i).EdgeColor = 'white';
    h(i).LineWidth = 0.5;
end

% Formatting
xlabel('Area and Compartment', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Proportion of Total VGAT+', 'FontSize', 12, 'FontWeight', 'bold');
title('VGAT Colocalization Patterns by Area and Compartment', ...
      'FontSize', 14, 'FontWeight', 'bold');

% Set x-axis labels
set(gca, 'XTickLabel', x_labels);
xtickangle(45);

% Add legend
legend({'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+', 'VGAT+CB-PV-'}, ...
       'Location', 'eastoutside', 'FontSize', 10);

% Add vertical line to separate areas
line([3.5, 3.5], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);

% Format axes
% grid on;
% grid('minor');
ylim([0 1]);
yticks(0:0.1:1);
set(gca, 'FontSize', 10);

% Set figure background to white
set(gcf, 'Color', 'white');

% Optional: Save figure
saveas(gcf, 'VGAT_Colocalization_StackedBar_areaXcompartment.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_StackedBar_areaXcompartment.eps','Resolution',300,'ContentType','vector');








%% Plot data according to area and layer -- pie and stacked bar charts for proportion

% Pie charts
% Define areas and layers
areas = {'A24c', 'vA46'};
layers = {'Supra', 'Infra'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Create figure
figure('Position', [100, 100, 1000, 600]);

% Calculate proportions for each area-layer combination
subplot_counter = 1;

for layer_idx = 1:length(layers)
    for area_idx = 1:length(areas)
        
        % Filter data for current area and layer
        current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                          strcmp(data.Layer, layers{layer_idx}), :);
        
        % Calculate mean proportions
        cb_vgat_prop = mean(current_data.CBVGAToverVGAT, 'omitnan');
        pv_vgat_prop = mean(current_data.PVVGAToverVGAT, 'omitnan');
        cb_pv_vgat_prop = mean(current_data.CBPVVGAToverVGAT, 'omitnan');
        
        % Calculate VGAT+CB-PV- proportion (total - all colocalizations)
        vgat_only_prop = 1 - (cb_vgat_prop + pv_vgat_prop - cb_pv_vgat_prop);
        
        % Organize data for pie chart
        pie_data = [cb_vgat_prop - cb_pv_vgat_prop, ... % CB+VGAT+ only
                    pv_vgat_prop - cb_pv_vgat_prop, ... % PV+VGAT+ only  
                    cb_pv_vgat_prop, ...                % CB+PV+VGAT+
                    vgat_only_prop];                    % VGAT+CB-PV-
        
        pie_labels = {'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+', 'VGAT+CB-PV-'};
        
        % Define colors for pie slices
        base_color = area_colors{area_idx};
        pie_colors = [base_color * 0.5;      % Darker for CB+VGAT+
                      base_color * 1.0;      % Base color for PV+VGAT+
                      base_color * 0.1;      % Darkest for triple colocalization
                      [0.8 0.8 0.8]];    % Lighter for VGAT only
        
        % Create subplot
        subplot(2, 2, subplot_counter);
        
        % Create pie chart
        p = pie(pie_data);
        
        % Color the pie slices
        for i = 1:2:length(p)
            slice_idx = (i+1)/2;
            p(i).FaceColor = pie_colors(slice_idx, :);
            p(i).EdgeColor = 'white';
            p(i).LineWidth = 1;
        end
        
        % Add title
        layer_name = layers{layer_idx};
        if strcmp(layer_name, 'Supra')
            layer_display = 'Supragranular';
        else
            layer_display = 'Infragranular';
        end
        title_str = sprintf('%s %s', areas{area_idx}, layer_display);
        title(title_str, 'FontSize', 12, 'FontWeight', 'bold');
        
        % Add legend only for the first subplot
        if subplot_counter == 1
            legend(pie_labels, 'Location', 'eastoutside', 'FontSize', 10);
        end
        
        subplot_counter = subplot_counter + 1;
    end
end

% Add overall figure title
sgtitle('VGAT apposition Colocalization Patterns by Area and Layer', ...
        'FontSize', 16, 'FontWeight', 'bold');

% Adjust subplot spacing
set(gcf, 'Color', 'white');

% Optional: Save figure
saveas(gcf, 'VGAT_Colocalization_Layer_Pie_Charts_areaXlayer.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_Pie_Charts_areaXlayer.eps','Resolution',300,'ContentType','vector');

% saveas(gcf, 'VGAT_Colocalization_Layer_Pie_Charts.fig', 'fig');


% Stacked Bar Charts for Area x Layer

% Define areas and layers
areas = {'A24c', 'vA46'};
layers = {'Supra', 'Infra'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Create figure
figure('Position', [100, 100, 800, 600]);

% Prepare data for stacked bar chart
bar_data = [];
x_labels = {};

for area_idx = 1:length(areas)
    for layer_idx = 1:length(layers)
        % Filter data for current area and layer
        current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                          strcmp(data.Layer, layers{layer_idx}), :);
        
        % Calculate mean proportions
        cb_vgat_prop = mean(current_data.CBVGAToverVGAT, 'omitnan');
        pv_vgat_prop = mean(current_data.PVVGAToverVGAT, 'omitnan');
        cb_pv_vgat_prop = mean(current_data.CBPVVGAToverVGAT, 'omitnan');
        
        % Calculate VGAT+CB-PV- proportion (total - all colocalizations)
        vgat_only_prop = 1 - (cb_vgat_prop + pv_vgat_prop - cb_pv_vgat_prop);
        
        % Organize data for stacked bar
        stack_data = [cb_vgat_prop - cb_pv_vgat_prop, ... % CB+VGAT+ only
                      pv_vgat_prop - cb_pv_vgat_prop, ... % PV+VGAT+ only  
                      cb_pv_vgat_prop, ...                % CB+PV+VGAT+
                      vgat_only_prop];                    % VGAT+CB-PV-
        
        bar_data = [bar_data; stack_data];
        
        % Create x-axis labels
        layer_name = layers{layer_idx};
        if strcmp(layer_name, 'Supra')
            layer_display = 'Supragranular';
        else
            layer_display = 'Infragranular';
        end
        
        x_labels{end+1} = sprintf('%s %s', areas{area_idx}, layer_display);
    end
end

% Create stacked bar chart
h = bar(bar_data, 'stacked', 'BarWidth', 0.8);

% Define colors for each stack component
stack_colors = [0.2 0.5 0.2;    % Dark green for CB+VGAT+
                0.8 0.2 0.2;    % Red for PV+VGAT+
                0.4 0.2 0.8;    % Purple for CB+PV+VGAT+
                0.8 0.8 0.8];   % Light gray for VGAT+CB-PV-

% Color each stack component
for i = 1:length(h)
    h(i).FaceColor = stack_colors(i, :);
    h(i).EdgeColor = 'white';
    h(i).LineWidth = 0.5;
end

% Formatting
xlabel('Area and Layer', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Proportion of Total VGAT+', 'FontSize', 12, 'FontWeight', 'bold');
title('VGAT Colocalization Patterns by Area and Layer', ...
      'FontSize', 14, 'FontWeight', 'bold');

% Set x-axis labels
set(gca, 'XTickLabel', x_labels);
xtickangle(45);

% Add legend
legend({'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+', 'VGAT+CB-PV-'}, ...
       'Location', 'eastoutside', 'FontSize', 10);

% Add vertical line to separate areas
line([2.5, 2.5], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);

% Format axes
% grid on;
% grid('minor');
ylim([0 1]);
yticks(0:0.1:1);
set(gca, 'FontSize', 10);

% Set figure background to white
set(gcf, 'Color', 'white');

% Optional: Save figure
saveas(gcf, 'VGAT_Colocalization_StackedBar_areaXlayer.png', 'png');
exportgraphics(gcf,'VGAT_Colocalization_StackedBar_areaXlayer.eps','Resolution',300,'ContentType','vector');
















%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Colocalization with AlphA5 subunit
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Standardized y scaling box plots 

%% Box plots with scatter for Area x Compartment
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Box plots with scatter for Area x Layer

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











%% Area-compartment plotting of A1 codistribution by area and compartment and puncta label

% Plot A1 codistribution data by label type - Four separate figures
% Assuming your data has columns for:
% - Area (e.g., 'A24c', 'vA46')
% - Compartment (e.g., 'distalDendrite', 'proximalDendrite', 'soma')
% - VGATonlyA1 (proportion of VGAT-only that codistributes with A1)
% - CBVGATA1 (proportion of CB+VGAT that codistributes with A1)
% - PVVGATA1 (proportion of PV+VGAT that codistributes with A1)
% - CBPVVGATA1 (proportion of CB+PV+VGAT that codistributes with A1)

% Define areas and compartments
areas = {'A24c', 'vA46'};
compartments = {'distalDendrite', 'proximalDendrite', 'soma'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Define label types and their corresponding data columns
label_types = {'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A1VGATonlyprop', 'A1CBVGATprop', 'A1PVVGATprop', 'A1CBPVVGATprop'};
label_colors = {[0.6 0.6 0.6], ... % Gray for VGAT only
                [0.2 0.8 0.2], ... % Green for CB+VGAT+
                [0.8 0.2 0.2], ... % Red for PV+VGAT+
                [0.4 0.2 0.8]};    % Purple for CB+PV+VGAT+

% Create four separate figures
for label_idx = 1:length(label_types)
    
    % Create new figure for this label type
    figure('Position', [100 + (label_idx-1)*50, 100 + (label_idx-1)*50, 1000, 600]);
    
    % Prepare data for bar chart
    bar_data = [];
    x_labels = {};
    error_data = [];
    
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            % Filter data for current area and compartment
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Compartment, compartments{comp_idx}), :);
            
            % Get the proportion data for current label type
            current_column = data_columns{label_idx};
            proportion_values = current_data.(current_column);
            
            % Calculate mean and standard error
            mean_prop = mean(proportion_values, 'omitnan');
            std_prop = std(proportion_values, 'omitnan');
            n_samples = sum(~isnan(proportion_values));
            se_prop = std_prop / sqrt(n_samples);
            
            bar_data = [bar_data; mean_prop];
            error_data = [error_data; se_prop];
            
            % Create x-axis labels
            comp_short = compartments{comp_idx};
            if contains(comp_short, 'distal')
                comp_short = 'Distal';
            elseif contains(comp_short, 'proximal')
                comp_short = 'Proximal';
            else
                comp_short = 'Soma';
            end
            
            x_labels{end+1} = sprintf('%s %s', areas{area_idx}, comp_short);
        end
    end
    
    % Create bar chart with error bars
    h = bar(bar_data, 'BarWidth', 0.8);
    hold on;
    
    % Add error bars
    errorbar(1:length(bar_data), bar_data, error_data, 'k', 'LineStyle', 'none', 'LineWidth', 1.5);
    
    % Color bars by area
    bar_colors = [];
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            bar_colors = [bar_colors; area_colors{area_idx}];
        end
    end
    
    % Apply colors to bars
    h.FaceColor = 'flat';
    h.CData = bar_colors;
    h.EdgeColor = 'white';
    h.LineWidth = 0.5;
    
    % Formatting
    xlabel('Area and Compartment', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Proportion Codistributing with A1', 'FontSize', 12, 'FontWeight', 'bold');
    title(sprintf('%s Codistribution with A1 by Area and Compartment', label_types{label_idx}), ...
          'FontSize', 14, 'FontWeight', 'bold');
    
    % Set x-axis labels
    set(gca, 'XTickLabel', x_labels);
    xtickangle(0);
    
    % Add vertical line to separate areas
    line([3.5, 3.5], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
    
    % Add area legend
    area_legend = [];
    for area_idx = 1:length(areas)
        area_legend(area_idx) = bar(NaN, NaN, 'FaceColor', area_colors{area_idx});
    end
    legend(area_legend, areas, 'Location', 'northeast', 'FontSize', 10);
    
    % Format axes
    grid on;
    grid('minor');
    ylim([0 1]);
    yticks(0:0.1:1);
    set(gca, 'FontSize', 10);
    
    % Set figure background to white
    set(gcf, 'Color', 'white');
    
    % Add text annotations for sample sizes (optional)
    for i = 1:length(bar_data)
        area_idx = ceil(i/3);
        comp_idx = mod(i-1, 3) + 1;
        current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                          strcmp(data.Compartment, compartments{comp_idx}), :);
        n_samples = sum(~isnan(current_data.(current_column)));
        text(i, bar_data(i) + error_data(i) + 0.02, sprintf('n=%d', n_samples), ...
             'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    
    % Save figure
    filename_base = strrep(label_types{label_idx}, '+', '');
    filename_base = strrep(filename_base, ' ', '_');
    saveas(gcf, sprintf('%s_A1_codistribution.png', filename_base), 'png');
    % exportgraphics(gcf, sprintf('%s_A1_codistribution.eps', filename_base), 'Resolution', 300, 'ContentType', 'vector');
    
    hold off;
end

% Alternative: Combined figure with subplots (if you prefer all in one figure)
figure('Position', [100, 100, 1400, 1000]);

for label_idx = 1:length(label_types)
    subplot(2, 2, label_idx);
    
    % Prepare data for bar chart
    bar_data = [];
    x_labels = {};
    error_data = [];
    
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            % Filter data for current area and compartment
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Compartment, compartments{comp_idx}), :);
            
            % Get the proportion data for current label type
            current_column = data_columns{label_idx};
            proportion_values = current_data.(current_column);
            
            % Calculate mean and standard error
            mean_prop = mean(proportion_values, 'omitnan');
            std_prop = std(proportion_values, 'omitnan');
            n_samples = sum(~isnan(proportion_values));
            se_prop = std_prop / sqrt(n_samples);
            
            bar_data = [bar_data; mean_prop];
            error_data = [error_data; se_prop];
            
            % Create x-axis labels
            comp_short = compartments{comp_idx};
            if contains(comp_short, 'distal')
                comp_short = 'Distal';
            elseif contains(comp_short, 'proximal')
                comp_short = 'Proximal';
            else
                comp_short = 'Soma';
            end
            
            x_labels{end+1} = sprintf('%s %s', areas{area_idx}, comp_short);
        end
    end
    
    % Create bar chart with error bars
    h = bar(bar_data, 'BarWidth', 0.8);
    hold on;
    
    % Add error bars
    errorbar(1:length(bar_data), bar_data, error_data, 'k', 'LineStyle', 'none', 'LineWidth', 1);
    
    % Color bars by area
    bar_colors = [];
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(compartments)
            bar_colors = [bar_colors; area_colors{area_idx}];
        end
    end
    
    % Apply colors to bars
    h.FaceColor = 'flat';
    h.CData = bar_colors;
    h.EdgeColor = 'white';
    h.LineWidth = 0.5;
    
    % Formatting
    xlabel('Area and Compartment', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Proportion with A1', 'FontSize', 10, 'FontWeight', 'bold');
    title(sprintf('%s + A1', label_types{label_idx}), 'FontSize', 12, 'FontWeight', 'bold');
    
    % Set x-axis labels
    set(gca, 'XTickLabel', x_labels);
    xtickangle(45);
    
    % Add vertical line to separate areas
    line([3.5, 3.5], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
    
    % Format axes
    grid on;
    ylim([0 1]);
    yticks(0:0.2:1);
    set(gca, 'FontSize', 9);
    
    hold off;
end

% Add overall title and legend to combined figure
sgtitle('A1 Codistribution by Label Type, Area, and Compartment', 'FontSize', 16, 'FontWeight', 'bold');

% % Add a single legend for areas
% h_legend = [];
% for area_idx = 1:length(areas)
%     h_legend(area_idx) = bar(NaN, NaN, 'FaceColor', area_colors{area_idx});
% end
% legend(h_legend, areas);

% Set figure background to white
set(gcf, 'Color', 'white');

% Save combined figure
saveas(gcf, 'A1_codistribution_combined.png', 'png');
exportgraphics(gcf, 'A1_codistribution_combined.eps', 'Resolution', 300, 'ContentType', 'vector');





%% Area-layer plotting of A1 codistribution by area and layer and puncta label

% Plot A1 codistribution data by label type - Four separate figures
% Assuming your data has columns for:
% - Area (e.g., 'A24c', 'vA46')
% - Layer (e.g., 'Supra', 'Infra')
% - A1VGATonlyprop (proportion of VGAT-only that codistributes with A1)
% - A1CBVGATprop (proportion of CB+VGAT that codistributes with A1)
% - A1PVVGATprop (proportion of PV+VGAT that codistributes with A1)
% - A1CBPVVGATprop (proportion of CB+PV+VGAT that codistributes with A1)

% Define areas and layers
areas = {'A24c', 'vA46'};
layers = {'Supra', 'Infra'};
area_colors = {[1 0 0], [0 0 1]}; % Red for A24c, Blue for vA46

% Define label types and their corresponding data columns
label_types = {'VGAT only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};
data_columns = {'A1VGATonlyprop', 'A1CBVGATprop', 'A1PVVGATprop', 'A1CBPVVGATprop'};
label_colors = {[0.6 0.6 0.6], ... % Gray for VGAT only
                [0.2 0.8 0.2], ... % Green for CB+VGAT+
                [0.8 0.2 0.2], ... % Red for PV+VGAT+
                [0.4 0.2 0.8]};    % Purple for CB+PV+VGAT+

% Create four separate figures
for label_idx = 1:length(label_types)
    
    % Create new figure for this label type
    figure('Position', [100 + (label_idx-1)*50, 100 + (label_idx-1)*50, 1000, 600]);
    
    % Prepare data for bar chart
    bar_data = [];
    x_labels = {};
    error_data = [];
    
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(layers)
            % Filter data for current area and layer
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{comp_idx}), :);
            
            % Get the proportion data for current label type
            current_column = data_columns{label_idx};
            proportion_values = current_data.(current_column);
            
            % Calculate mean and standard error
            mean_prop = mean(proportion_values, 'omitnan');
            std_prop = std(proportion_values, 'omitnan');
            n_samples = sum(~isnan(proportion_values));
            se_prop = std_prop / sqrt(n_samples);
            
            bar_data = [bar_data; mean_prop];
            error_data = [error_data; se_prop];
            
            % Create x-axis labels
            comp_short = layers{comp_idx};
            if contains(comp_short, 'Supra')
                comp_short = 'Supragranular';
            elseif contains(comp_short, 'Infra')
                comp_short = 'Infragranular';
            else
                comp_short = 'unknown';
            end
            
            x_labels{end+1} = sprintf('%s %s', areas{area_idx}, comp_short);
        end
    end
    
    % Create bar chart with error bars
    h = bar(bar_data, 'BarWidth', 0.8);
    hold on;
    
    % Add error bars
    errorbar(1:length(bar_data), bar_data, error_data, 'k', 'LineStyle', 'none', 'LineWidth', 1.5);
    
    % Color bars by area
    bar_colors = [];
    for area_idx = 1:length(areas)
        for layer_idx = 1:length(layers)
            bar_colors = [bar_colors; area_colors{area_idx}];
        end
    end
    
    % Apply colors to bars
    h.FaceColor = 'flat';
    h.CData = bar_colors;
    h.EdgeColor = 'white';
    h.LineWidth = 0.5;
    
    % Formatting
    xlabel('Area and Layer', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Proportion Codistributing with A1', 'FontSize', 12, 'FontWeight', 'bold');
    title(sprintf('%s Codistribution with A1 by Area and Layer', label_types{label_idx}), ...
          'FontSize', 14, 'FontWeight', 'bold');
    
    % Set x-axis labels
    set(gca, 'XTickLabel', x_labels);
    xtickangle(0);
    
    % Add vertical line to separate areas
    line([2.5, 2.5], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
    
    % Add area legend
    area_legend = [];
    for area_idx = 1:length(areas)
        area_legend(area_idx) = bar(NaN, NaN, 'FaceColor', area_colors{area_idx});
    end
    legend(area_legend, areas, 'Location', 'northeast', 'FontSize', 10);
    
    % Format axes
    grid on;
    grid('minor');
    ylim([0 1]);
    yticks(0:0.1:1);
    set(gca, 'FontSize', 10);
    
    % Set figure background to white
    set(gcf, 'Color', 'white');
    
    % Add text annotations for sample sizes (optional)
    for i = 1:length(bar_data)
        area_idx = ceil(i/2);
        layer_idx = mod(i-1, 2) + 1;
        current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                          strcmp(data.Layer, layers{layer_idx}), :);
        n_samples = sum(~isnan(current_data.(current_column)));
        text(i, bar_data(i) + error_data(i) + 0.02, sprintf('n=%d', n_samples), ...
             'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    
    % Save figure
    filename_base = strrep(label_types{label_idx}, '+', '');
    filename_base = strrep(filename_base, ' ', '_');
    saveas(gcf, sprintf('%s_A1_codistribution_layer.png', filename_base), 'png');
    exportgraphics(gcf, sprintf('%s_A1_codistribution_layer.eps', filename_base), 'Resolution', 300, 'ContentType', 'vector');
    
    hold off;
end

% Alternative: Combined figure with subplots (if you prefer all in one figure)
figure('Position', [100, 100, 1400, 1000]);

for label_idx = 1:length(label_types)
    subplot(2, 2, label_idx);
    
    % Prepare data for bar chart
    bar_data = [];
    x_labels = {};
    error_data = [];
    
    for area_idx = 1:length(areas)
        for comp_idx = 1:length(layers)
            % Filter data for current area and layer
            current_data = data(strcmp(data.Area, areas{area_idx}) & ...
                              strcmp(data.Layer, layers{comp_idx}), :);
            
            % Get the proportion data for current label type
            current_column = data_columns{label_idx};
            proportion_values = current_data.(current_column);
            
            % Calculate mean and standard error
            mean_prop = mean(proportion_values, 'omitnan');
            std_prop = std(proportion_values, 'omitnan');
            n_samples = sum(~isnan(proportion_values));
            se_prop = std_prop / sqrt(n_samples);
            
            bar_data = [bar_data; mean_prop];
            error_data = [error_data; se_prop];
            
            % Create x-axis labels
            comp_short = layers{comp_idx};
            if contains(comp_short, 'Supra')
                comp_short = 'Supragranular';
            elseif contains(comp_short, 'Infra')
                comp_short = 'Infragranular';
            else
                comp_short = 'unknown';
            end
            
            x_labels{end+1} = sprintf('%s %s', areas{area_idx}, comp_short);
        end
    end
    
    % Create bar chart with error bars
    h = bar(bar_data, 'BarWidth', 0.8);
    hold on;
    
    % Add error bars
    errorbar(1:length(bar_data), bar_data, error_data, 'k', 'LineStyle', 'none', 'LineWidth', 1);
    
    % Color bars by area
    bar_colors = [];
    for area_idx = 1:length(areas)
        for layer_idx = 1:length(layers)
            bar_colors = [bar_colors; area_colors{area_idx}];
        end
    end
    
    % Apply colors to bars
    h.FaceColor = 'flat';
    h.CData = bar_colors;
    h.EdgeColor = 'white';
    h.LineWidth = 0.5;
    
    % Formatting
    xlabel('Area and Layer', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('Proportion with A1', 'FontSize', 10, 'FontWeight', 'bold');
    title(sprintf('%s + A1', label_types{label_idx}), 'FontSize', 12, 'FontWeight', 'bold');
    
    % Set x-axis labels
    set(gca, 'XTickLabel', x_labels);
    xtickangle(45);
    
    % Add vertical line to separate areas
    line([2.5, 2.5], ylim, 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
    
    % Format axes
    grid on;
    ylim([0 1]);
    yticks(0:0.2:1);
    set(gca, 'FontSize', 9);
    
    hold off;
end

% Add overall title and legend to combined figure
sgtitle('A1 Codistribution by Label Type, Area, and Layer', 'FontSize', 16, 'FontWeight', 'bold');

% % Add a single legend for areas
% h_legend = [];
% for area_idx = 1:length(areas)
%     h_legend(area_idx) = bar(NaN, NaN, 'FaceColor', area_colors{area_idx});
% end
% legend(h_legend, areas, 'Position', [0.92, 0.45, 0.05, 0.1]);

% Set figure background to white
set(gcf, 'Color', 'white');

% Save combined figure
saveas(gcf, 'A1_codistribution_combined_layer.png', 'png');
exportgraphics(gcf, 'A1_codistribution_combined_layer.eps', 'Resolution', 300, 'ContentType', 'vector');


































%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Conditional probability for A1 with each VGAT puncta population
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Conditional Probability Analysis for AlphA1 Selective Targeting
% This analysis tests whether AlphA1 selectively targets specific interneuron populations
% beyond what would be expected from passive distribution

disp('======================================= CONDITIONAL PROBABILITY ANALYSIS FOR ALPHA1 TARGETING =======================================');

% Define the GABAergic marker types we want to compare
marker_types = {'VGATonly', 'CBVGAT', 'PVVGAT', 'CBPVVGAT'};
marker_labels = {'VGAT-only', 'CB+VGAT+', 'PV+VGAT+', 'CB+PV+VGAT+'};

% Initialize results table
conditional_prob_results = table();

% Get unique combinations of Area and Compartment for analysis
area_compartment_combinations = unique(data(:, {'Area', 'Compartment'}), 'rows');

fprintf('\nCalculating conditional probabilities P(AlphA1 | GABAergic_marker)...\n');

for combo_idx = 1:height(area_compartment_combinations)
    current_area = area_compartment_combinations.Area{combo_idx};
    current_compartment = area_compartment_combinations.Compartment{combo_idx};
    
    % Filter data for current area-compartment combination
    subset_data = data(strcmp(data.Area, current_area) & ...
                      strcmp(data.Compartment, current_compartment), :);
    
    if height(subset_data) < 3  % Skip if too few observations
        continue;
    end
    
    fprintf('  Processing %s - %s (n=%d)\n', current_area, current_compartment, height(subset_data));
    
    % Calculate conditional probabilities for each marker type
    conditional_probs = zeros(1, length(marker_types));
    sample_sizes = zeros(1, length(marker_types));
    
    for marker_idx = 1:length(marker_types)
        marker = marker_types{marker_idx};
        
        % Get total counts and A1 colocalized counts for this marker
        if strcmp(marker, 'VGATonly')
            total_marker_col = 'totalVGATonly';
            A1_marker_col = 'totalA1VGATonly';
        elseif strcmp(marker, 'CBVGAT')
            total_marker_col = 'totalCBVGAT';
            A1_marker_col = 'totalA1CBVGAT';
        elseif strcmp(marker, 'PVVGAT')
            total_marker_col = 'totalPVVGAT';
            A1_marker_col = 'totalA1PVVGAT';
        elseif strcmp(marker, 'CBPVVGAT')
            total_marker_col = 'totalCBPVVGAT';
            A1_marker_col = 'totalA1CBPVVGAT';
        end
        
        % Calculate P(AlphA1 | Marker) for each cell, then take mean
        total_marker_counts = subset_data.(total_marker_col);
        A1_marker_counts = subset_data.(A1_marker_col);
        
        % Only include cells where the marker is present (avoid division by zero)
        valid_cells = total_marker_counts > 0;
        
        if sum(valid_cells) > 0
            cell_conditional_probs = A1_marker_counts(valid_cells) ./ total_marker_counts(valid_cells);
            conditional_probs(marker_idx) = mean(cell_conditional_probs, 'omitnan');
            sample_sizes(marker_idx) = sum(valid_cells);
        else
            conditional_probs(marker_idx) = NaN;
            sample_sizes(marker_idx) = 0;
        end
    end
    
    % Store results
    temp_row = table();
    temp_row.Area = {current_area};
    temp_row.Compartment = {current_compartment};
    temp_row.P_A1_given_VGATonly = conditional_probs(1);
    temp_row.P_A1_given_CBVGAT = conditional_probs(2);
    temp_row.P_A1_given_PVVGAT = conditional_probs(3);
    temp_row.P_A1_given_CBPVVGAT = conditional_probs(4);
    temp_row.n_VGATonly = sample_sizes(1);
    temp_row.n_CBVGAT = sample_sizes(2);
    temp_row.n_PVVGAT = sample_sizes(3);
    temp_row.n_CBPVVGAT = sample_sizes(4);
    
    conditional_prob_results = [conditional_prob_results; temp_row];
end

% Display results
disp('Conditional Probability Results: P(AlphA1 | GABAergic Marker)');
disp(conditional_prob_results);

%% Statistical comparisons of conditional probabilities

disp('======================================= STATISTICAL COMPARISON OF CONDITIONAL PROBABILITIES =======================================');

% Prepare data for statistical testing
comparison_data = [];
group_labels = {};
area_labels = {};
compartment_labels = {};

for combo_idx = 1:height(conditional_prob_results)
    current_row = conditional_prob_results(combo_idx, :);
    current_area = current_row.Area{1};
    current_compartment = current_row.Compartment{1};
    
    % Get the subset data for this area-compartment combination
    subset_data = data(strcmp(data.Area, current_area) & ...
                      strcmp(data.Compartment, current_compartment), :);
    
    % Calculate individual cell conditional probabilities for each marker
    for marker_idx = 1:length(marker_types)
        marker = marker_types{marker_idx};
        
        if strcmp(marker, 'VGATonly')
            total_col = 'totalVGATonly';
            A1_col = 'totalA1VGATonly';
        elseif strcmp(marker, 'CBVGAT')
            total_col = 'totalCBVGAT';
            A1_col = 'totalA1CBVGAT';
        elseif strcmp(marker, 'PVVGAT')
            total_col = 'totalPVVGAT';
            A1_col = 'totalA1PVVGAT';
        elseif strcmp(marker, 'CBPVVGAT')
            total_col = 'totalCBPVVGAT';
            A1_col = 'totalA1CBPVVGAT';
        end
        
        total_counts = subset_data.(total_col);
        A1_counts = subset_data.(A1_col);
        
        % Only include cells where the marker is present
        valid_cells = total_counts > 0;
        
        if sum(valid_cells) > 0
            cell_probs = A1_counts(valid_cells) ./ total_counts(valid_cells);
            
            % Add to comparison data
            comparison_data = [comparison_data; cell_probs];
            group_labels = [group_labels; repmat(marker_labels(marker_idx), length(cell_probs), 1)];
            area_labels = [area_labels; repmat({current_area}, length(cell_probs), 1)];
            compartment_labels = [compartment_labels; repmat({current_compartment}, length(cell_probs), 1)];
        end
    end
end

% Perform pairwise comparisons using Kruskal-Wallis test (non-parametric)
fprintf('\nPerforming pairwise comparisons of conditional probabilities...\n');

unique_markers = unique(group_labels);
n_markers = length(unique_markers);

% Initialize p-value matrix
p_matrix = ones(n_markers, n_markers);

for i = 1:n_markers
    for j = (i+1):n_markers
        group1_data = comparison_data(strcmp(group_labels, unique_markers{i}));
        group2_data = comparison_data(strcmp(group_labels, unique_markers{j}));
        
        if length(group1_data) > 2 && length(group2_data) > 2
            % Use Wilcoxon rank-sum test (Mann-Whitney U)
            p_val = ranksum(group1_data, group2_data);
            p_matrix(i, j) = p_val;
            p_matrix(j, i) = p_val;
        end
    end
end

% Apply FDR correction to all pairwise comparisons
upper_tri_idx = triu(true(n_markers), 1);
p_vals_for_correction = p_matrix(upper_tri_idx);
p_vals_corrected = mafdr(p_vals_for_correction, 'BHFDR', true);

% Put corrected p-values back into matrix
p_matrix_corrected = zeros(n_markers, n_markers);
p_matrix_corrected(upper_tri_idx) = p_vals_corrected;
p_matrix_corrected = p_matrix_corrected + p_matrix_corrected' - eye(n_markers);

% Display results
fprintf('\nPairwise comparison results (Wilcoxon rank-sum test with FDR correction):\n');
for i = 1:n_markers
    for j = (i+1):n_markers
        fprintf('  %s vs %s: p = %.6f (corrected: %.6f)', ...
                unique_markers{i}, unique_markers{j}, ...
                p_matrix(i,j), p_matrix_corrected(i,j));
        if p_matrix_corrected(i,j) < 0.01
            fprintf(' ***');
        elseif p_matrix_corrected(i,j) < 0.05
            fprintf(' *');
        end
        fprintf('\n');
    end
end

%% Visualization of conditional probabilities

figure('Position', [100, 100, 1200, 800]);

% Create boxplot comparing conditional probabilities across marker types
subplot(2, 2, 1);
boxplot(comparison_data, group_labels, 'Colors', 'k');
title('P(AlphA1 | GABAergic Marker)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Conditional Probability', 'FontSize', 12);
xlabel('GABAergic Marker Type', 'FontSize', 12);
xtickangle(45);
grid on;

% Add individual data points with jitter
hold on;
unique_groups = unique(group_labels);
for i = 1:length(unique_groups)
    group_data = comparison_data(strcmp(group_labels, unique_groups{i}));
    x_pos = i + 0.1 * (rand(length(group_data), 1) - 0.5);
    scatter(x_pos, group_data, 30, 'r', 'filled', 'MarkerFaceAlpha', 0.6);
end

% Create heatmap of mean conditional probabilities by area and compartment
subplot(2, 2, [2, 4]);

% Reshape data for heatmap
areas = unique(conditional_prob_results.Area);
compartments = unique(conditional_prob_results.Compartment);
heatmap_data = NaN(length(areas) * length(compartments), length(marker_types));
heatmap_labels = {};

row_idx = 1;
for area_idx = 1:length(areas)
    for comp_idx = 1:length(compartments)
        matching_row = strcmp(conditional_prob_results.Area, areas{area_idx}) & ...
                      strcmp(conditional_prob_results.Compartment, compartments{comp_idx});
        
        if any(matching_row)
            row_data = conditional_prob_results(matching_row, :);
            heatmap_data(row_idx, 1) = row_data.P_A1_given_VGATonly;
            heatmap_data(row_idx, 2) = row_data.P_A1_given_CBVGAT;
            heatmap_data(row_idx, 3) = row_data.P_A1_given_PVVGAT;
            heatmap_data(row_idx, 4) = row_data.P_A1_given_CBPVVGAT;
        end
        
        comp_short = compartments{comp_idx};
        if contains(comp_short, 'distal')
            comp_short = 'Distal';
        elseif contains(comp_short, 'proximal')
            comp_short = 'Proximal';
        else
            comp_short = 'Soma';
        end
        heatmap_labels{row_idx} = sprintf('%s %s', areas{area_idx}, comp_short);
        row_idx = row_idx + 1;
    end
end

% Remove rows with all NaN
valid_rows = ~all(isnan(heatmap_data), 2);
heatmap_data = heatmap_data(valid_rows, :);
heatmap_labels = heatmap_labels(valid_rows);

% Create heatmap
h = heatmap(marker_labels, heatmap_labels, heatmap_data, ...
           'Colormap', parula, 'MissingDataColor', [0.8 0.8 0.8]);
h.Title = 'P(AlphA1 | GABAergic Marker) by Area and Compartment';
h.XLabel = 'Area - Compartment';
h.YLabel = 'GABAergic Marker Type';

% Summary statistics subplot
subplot(2, 2, 3);
marker_means = zeros(1, length(unique_markers));
marker_sems = zeros(1, length(unique_markers));

for i = 1:length(unique_markers)
    group_data = comparison_data(strcmp(group_labels, unique_markers{i}));
    marker_means(i) = mean(group_data, 'omitnan');
    marker_sems(i) = std(group_data, 'omitnan') / sqrt(sum(~isnan(group_data)));
end

bar(marker_means, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'k');
hold on;
errorbar(1:length(marker_means), marker_means, marker_sems, 'k', 'LineStyle', 'none', 'LineWidth', 2);

title('Mean P(AlphA1 | GABAergic Marker)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Mean Conditional Probability', 'FontSize', 12);
xlabel('GABAergic Marker Type', 'FontSize', 12);
set(gca, 'XTickLabel', unique_markers);
xtickangle(45);
grid on;

% Add significance indicators
max_height = max(marker_means + marker_sems);
y_increment = max_height * 0.1;

comparison_counter = 0;
for i = 1:n_markers
    for j = (i+1):n_markers
        if p_matrix_corrected(i,j) < 0.05
            comparison_counter = comparison_counter + 1;
            y_pos = max_height + comparison_counter * y_increment;
            
            % Draw significance bar
            line([i, j], [y_pos, y_pos], 'Color', 'k', 'LineWidth', 1);
            line([i, i], [y_pos - y_increment*0.2, y_pos], 'Color', 'k', 'LineWidth', 1);
            line([j, j], [y_pos - y_increment*0.2, y_pos], 'Color', 'k', 'LineWidth', 1);
            
            % Add significance symbol
            if p_matrix_corrected(i,j) < 0.001
                sig_symbol = '***';
            elseif p_matrix_corrected(i,j) < 0.01
                sig_symbol = '**';
            else
                sig_symbol = '*';
            end
            
            text((i+j)/2, y_pos + y_increment*0.1, sig_symbol, ...
                 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
    end
end

sgtitle('AlphA1 Conditional Probability Analysis', 'FontSize', 16, 'FontWeight', 'bold');
set(gcf, 'Color', 'white');

% Save results and figures
writetable(conditional_prob_results, 'alphA1_conditional_probabilities.csv');
saveas(gcf, 'AlphA1_ConditionalProbability_Analysis.png', 'png');
exportgraphics(gcf, 'AlphA1_ConditionalProbability_Analysis.eps', 'Resolution', 300, 'ContentType', 'vector');

fprintf('\nConditional probability analysis complete.\n');
fprintf('Results saved to: alphA1_conditional_probabilities.csv\n');
fprintf('Figure saved as: AlphA1_ConditionalProbability_Analysis.png/eps\n');

%% Interpretation helper
fprintf('\n======================================= INTERPRETATION =======================================\n');
fprintf('Conditional probability P(AlphA1 | GABAergic_marker) tells you:\n');
fprintf('- How likely a GABAergic punctum of each type is to contain AlphA1\n');
fprintf('- Values significantly different from each other suggest selective targeting\n');
fprintf('- Higher values indicate AlphA1 preference for that interneuron population\n');
fprintf('- This analysis controls for the underlying distribution of GABAergic markers\n\n');

% Calculate and display preference ranking
[sorted_means, sort_idx] = sort(marker_means, 'descend');
fprintf('AlphA1 targeting preference ranking (highest to lowest):\n');
for i = 1:length(sorted_means)
    fprintf('  %d. %s: %.3f ± %.3f\n', i, unique_markers{sort_idx(i)}, ...
            sorted_means(i), marker_sems(sort_idx(i)));
end