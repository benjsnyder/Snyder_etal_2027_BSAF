%% Boxplots for GABAAR Analysis
% This script plots data by the following parameters:
% Area, Layer, Age, RC Location

clc; clear; close all;

%% Configuration Section
% Execute the plotting - ALL PLOT TYPES
% List of all available plot modes
allPlotModes = {'by_area', 'by_layer', 'by_age', 'by_rc', 'by_sex', ...
                'by_area_layer', 'by_area_within_layer', 'by_area_rc', 'by_area_within_rc', ...
                'by_age_area', 'by_age_sex'};

% Define which plotting mode to use
plotMode = 'by_area';  % Options: 'by_area', 'by_layer', 'by_age', 'by_rc', 'by_sex', 'by_area_layer', 'by_area_within_layer', 'by_age_area', 'by_age_sex'
% Define which plotting modes to use (select multiple)
plotModesToRun = {'by_area', 'by_layer', 'by_rc',  ...
                'by_area_layer', 'by_area_within_layer', 'by_area_rc', 'by_area_within_rc', ...
                };

% Choose markers to analyze
markersToPlot = {'Alpha1', 'Alpha5', 'VGAT', 'CB', 'PV', 'Alpha1-MAP2', 'Alpha5-MAP2', 'PV-VGAT', 'CB-VGAT'};

% Area filtering - set to empty to include all areas, or specify areas to include
areasToInclude = {'A24c', 'vA46'};  % Set to {} to include all areas
% areasToInclude = {};  % Uncomment this line to include all areas

% Output directory
outputPlotDir = 'plots_multiparameter_boxplots/';

%% Load and Process Data (using your existing framework)
fprintf('Loading data from CSV file...\n');
data = readtable('PA_A24c_vA46.csv');

% Define key parameters (from your script)
areas = {'A25', 'A32', 'A24c', 'mA9', 'LA9', 'dA46', 'vA46'};
layers = {'L1', 'L23', 'L56'};
rcLocations = {'Rostral', 'Caudal'};

% Apply area filtering if specified
if ~isempty(areasToInclude)
    fprintf('Filtering data to include only areas: %s\n', strjoin(areasToInclude, ', '));
    areaFilter = ismember(data.Area, areasToInclude);
    data = data(areaFilter, :);
    areas = areasToInclude;  % Update areas list for plotting
    fprintf('Data filtered. Remaining rows: %d\n', height(data));
end

%% Add demographic and batch information to dataset
fprintf('Adding demographic and batch information...\n');

% Initialize new columns if they don't exist
if ~ismember('Age', data.Properties.VariableNames)
    data.Age = NaN(height(data), 1);
end
if ~ismember('Sex', data.Properties.VariableNames)
    data.Sex = cell(height(data), 1);
end
if ~ismember('RCLocation', data.Properties.VariableNames)
    data.RCLocation = cell(height(data), 1);
end
if ~ismember('Batch', data.Properties.VariableNames)
    data.Batch = NaN(height(data), 1);
end

% Define case demographics (from your script)
case_demographics = table();
case_demographics.Case = {'AM215'; 'AM288'; 'AM289'; 'AM291'; 'AM292'; 'AM294'; 'AM295'; 'AM299'};
case_demographics.Age = [16.6, 16.0, 9.0, 13.7, 7.6, 9.6, 10.9, 8.6]'; % ages in years
case_demographics.Sex = {'M','M','M','F','M','F','M','F'}'; % sex values

% Assign demographics and extract RCLocation from Dataset for each row
for i = 1:height(data)
    currentCase = data.Case{i};
    
    % Check if Dataset column exists and extract RCLocation
    if ismember('Dataset', data.Properties.VariableNames)
        currentDataset = data.Dataset{i};
        
        % Extract RCLocation from Dataset
        if contains(currentDataset, 'R')
            data.RCLocation{i} = 'Rostral';
        elseif contains(currentDataset, 'C')
            data.RCLocation{i} = 'Caudal';
        end
    end
    
    % Assign demographics based on case
    caseIdx = strcmp(case_demographics.Case, currentCase);
    if any(caseIdx)
        data.Age(i) = case_demographics.Age(caseIdx);
        data.Sex{i} = case_demographics.Sex{caseIdx};
    end
end

% Convert to categorical variables
if ~isempty(data.Sex) && any(~cellfun(@isempty, data.Sex))
    data.Sex = categorical(data.Sex);
end
if ~isempty(data.RCLocation) && any(~cellfun(@isempty, data.RCLocation))
    data.RCLocation = categorical(data.RCLocation);
end

fprintf('Demographics added successfully.\n');

% Get unique ages from data (now that we've added them)
ages = unique(data.Age);
ages = ages(~isnan(ages));  % Remove NaN values
ages = sort(ages);

% Get unique sex values
if ismember('Sex', data.Properties.VariableNames) && iscategorical(data.Sex)
    sexValues = categories(data.Sex);
    sexValues = sexValues(~cellfun(@isempty, sexValues));
else
    sexValues = {};
end

% Your existing color scheme (updated for filtered areas if applicable)
if ~isempty(areasToInclude)
    % Create color map only for included areas
    % allAreaColors = [
    %     0.835, 0.369, 0.000;  % A25 - Orange
    %     0.800, 0.475, 0.655;  % A32 - Reddish Purple
    %     0.706, 0.016, 0.150;  % A24c - Vermillion
    %     0.230, 0.299, 0.754;  % mA9 - Blue
    %     0.009, 0.450, 0.700;  % LA9 - Sky Blue
    %     0.000, 0.620, 0.451;  % dA46 - Bluish Green
    %     0.337, 0.706, 0.914   % vA46 - Yellow
    % ];

    allAreaColors = [
        0.835, 0.369, 0.000;  % A25 - Orange
        0.800, 0.475, 0.655;  % A32 - Reddish Purple
        0, 0, 1;  % A24c - Vermillion
        0.230, 0.299, 0.754;  % mA9 - Blue
        0.009, 0.450, 0.700;  % LA9 - Sky Blue
        0.000, 0.620, 0.451;  % dA46 - Bluish Green
        1, 0, 0   % vA46 - Yellow
    ];

    allAreas = {'A25', 'A32', 'A24c', 'mA9', 'LA9', 'dA46', 'vA46'};
    
    % Filter colors to match included areas
    [~, colorIndices] = ismember(areasToInclude, allAreas);
    areaColors = allAreaColors(colorIndices, :);
else
    % areaColors = [
    %     0.835, 0.369, 0.000;  % A25 - Orange
    %     0.800, 0.475, 0.655;  % A32 - Reddish Purple
    %     0.706, 0.016, 0.150;  % A24c - Vermillion
    %     0.230, 0.299, 0.754;  % mA9 - Blue
    %     0.009, 0.450, 0.700;  % LA9 - Sky Blue
    %     0.000, 0.620, 0.451;  % dA46 - Bluish Green
    %     0.337, 0.706, 0.914   % vA46 - Yellow
    % ];
    areaColors = [
        0.835, 0.369, 0.000;  % A25 - Orange
        0.800, 0.475, 0.655;  % A32 - Reddish Purple
        0, 0, 1;  % A24c - Vermillion
        0.230, 0.299, 0.754;  % mA9 - Blue
        0.009, 0.450, 0.700;  % LA9 - Sky Blue
        0.000, 0.620, 0.451;  % dA46 - Bluish Green
        1, 0, 0   % vA46 - Yellow
    ];
end

areaColorMap = containers.Map(areas, num2cell(areaColors, 2));

% Create color schemes for other parameters
layerColors = [
    0.8, 0.2, 0.2;  % L1 - Red
    0.2, 0.8, 0.2;  % L23 - Green
    0.2, 0.2, 0.8   % L56 - Blue
];
layerColorMap = containers.Map(layers, num2cell(layerColors, 2));

rcColors = [
    0.6, 0.2, 0.8;  % Rostral - Purple
    0.8, 0.6, 0.2   % Caudal - Orange
];
rcColorMap = containers.Map(rcLocations, num2cell(rcColors, 2));

% Sex colors
if ~isempty(sexValues)
    sexColors = [
        0.2, 0.6, 0.9;  % Typically blue for one category
        0.9, 0.4, 0.6   % Typically pink/red for another category
    ];
    if length(sexValues) <= 2
        sexColorMap = containers.Map(sexValues, num2cell(sexColors(1:length(sexValues), :), 2));
    else
        % If more than 2 sex categories, create more colors
        sexColorMap = containers.Map();
        for i = 1:length(sexValues)
            ratio = (i-1) / max(1, length(sexValues)-1);
            sexColorMap(sexValues{i}) = [0.2 + 0.7*ratio, 0.4, 0.9 - 0.7*ratio];
        end
    end
else
    sexColorMap = containers.Map();
end

% Age colors (gradient from young to old)
ageColors = zeros(length(ages), 3);
for i = 1:length(ages)
    ratio = (i-1) / max(1, length(ages)-1);
    ageColors(i, :) = [0.2 + 0.6*ratio, 0.8 - 0.6*ratio, 0.3];  % Green to Red gradient
end
if ~isempty(ages)
    ageColorMap = containers.Map(num2cell(ages), num2cell(ageColors, 2));
else
    ageColorMap = containers.Map();
end

%% Process Data for Each Marker
results = struct();

for m = 1:length(markersToPlot)
    marker = markersToPlot{m};
    fprintf('Processing data for marker: %s\n', marker);
    
    % Filter data for this marker
    markerData = data(strcmp(data.Marker, marker), :);
    
    if height(markerData) == 0
        fprintf('Warning: No data found for marker %s\n', marker);
        continue;
    end
    
    % Convert to categorical if needed
    if ~iscategorical(markerData.Area)
        markerData.Area = categorical(markerData.Area);
    end
    if ~iscategorical(markerData.Layer)
        markerData.Layer = categorical(markerData.Layer);
    end
    if ~iscategorical(markerData.RCLocation)
        markerData.RCLocation = categorical(markerData.RCLocation);
    end
    
    % Store processed data
    markerFieldName = strrep(marker, '-', '_');
    results.(markerFieldName).data = markerData;
end

%% Main Plotting Function
function plotDataByParameter(results, markersToPlot, plotMode, areas, layers, ages, rcLocations, sexValues, ...
                           areaColorMap, layerColorMap, ageColorMap, rcColorMap, sexColorMap, outputPlotDir)
    
    switch plotMode
        case 'by_area'
            plotByArea(results, markersToPlot, areas, layers, rcLocations, areaColorMap, outputPlotDir);
        case 'by_layer'
            plotByLayer(results, markersToPlot, areas, layers, rcLocations, layerColorMap, outputPlotDir);
        case 'by_age'
            plotByAge(results, markersToPlot, areas, layers, ages, ageColorMap, outputPlotDir);
        case 'by_rc'
            plotByRCLocation(results, markersToPlot, areas, layers, rcLocations, rcColorMap, outputPlotDir);
        case 'by_sex'
            plotBySex(results, markersToPlot, areas, layers, sexValues, sexColorMap, outputPlotDir);
        case 'by_area_layer'
            plotByAreaLayer(results, markersToPlot, areas, layers, areaColorMap, outputPlotDir);
        case 'by_area_within_layer'
            plotByAreaWithinLayer(results, markersToPlot, areas, layers, areaColorMap, outputPlotDir);
        case 'by_area_rc'                    % NEW!
            plotByAreaRC(results, markersToPlot, areas, rcLocations, areaColorMap, outputPlotDir);
        case 'by_area_within_rc'             % NEW!
            plotByAreaWithinRC(results, markersToPlot, areas, rcLocations, areaColorMap, outputPlotDir);
        case 'by_age_area'
            plotByAgeArea(results, markersToPlot, areas, ages, areaColorMap, outputPlotDir);
        case 'by_age_sex'
            plotByAgeSex(results, markersToPlot, ages, sexValues, ageColorMap, outputPlotDir);
        otherwise
            fprintf('Unknown plot mode: %s\n', plotMode);
    end
end

%% Plot by Area (each area gets its own color, collapsed across other parameters)
function plotByArea(results, markersToPlot, areas, layers, rcLocations, areaColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Area\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Organize data by area (collapse across layers and RC locations)
        areaData = cell(1, length(areas));
        
        for aIdx = 1:length(areas)
            area = areas{aIdx};
            areaFilter = markerData.Area == categorical({area});
            areaSubset = markerData(areaFilter, :);
            
            if height(areaSubset) > 0
                areaData{aIdx} = areaSubset.PercentArea;
            end
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [100, 100, 1000, 600]);
        
        % Plot boxplots
        plotMultiBoxplots(areaData, areas, areaColorMap, sprintf('%s by Area', marker), 'Area', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_area', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_area/']);
        close(figHandle);
    end
end

%% Plot by Layer (each layer gets its own color, collapsed across other parameters)
function plotByLayer(results, markersToPlot, areas, layers, rcLocations, layerColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Layer\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Organize data by layer (collapse across areas and RC locations)
        layerData = cell(1, length(layers));
        
        for lIdx = 1:length(layers)
            layer = layers{lIdx};
            layerFilter = markerData.Layer == categorical({layer});
            layerSubset = markerData(layerFilter, :);
            
            if height(layerSubset) > 0
                layerData{lIdx} = layerSubset.PercentArea;
            end
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [100, 100, 800, 600]);
        
        % Plot boxplots
        plotMultiBoxplots(layerData, layers, layerColorMap, sprintf('%s by Layer', marker), 'Layer', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_layer', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_layer/']);
        close(figHandle);
    end
end

%% Plot by Age (if Age data is available)
function plotByAge(results, markersToPlot, areas, layers, ages, ageColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Age\n');
    
    if isempty(ages)
        fprintf('No age data available for plotting\n');
        return;
    end
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Check if Age column exists
        if ~ismember('Age', markerData.Properties.VariableNames)
            fprintf('Warning: No Age column found for marker %s\n', marker);
            continue;
        end
        
        % Organize data by age (collapse across areas, layers, RC locations)
        ageData = cell(1, length(ages));
        ageLabels = cell(1, length(ages));
        
        for ageIdx = 1:length(ages)
            age = ages(ageIdx);
            ageFilter = markerData.Age == age;
            ageSubset = markerData(ageFilter, :);
            
            if height(ageSubset) > 0
                ageData{ageIdx} = ageSubset.PercentArea;
            end
            ageLabels{ageIdx} = sprintf('%.1f yr', age);
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [100, 100, 1200, 600]);
        
        % Plot boxplots using age-specific function to handle numerical age keys
        plotMultiBoxplots_Age(ageData, ageLabels, ages, ageColorMap, sprintf('%s by Age', marker), 'Age', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_age', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_age/']);
        close(figHandle);
    end
end

%% Plot by RC Location
function plotByRCLocation(results, markersToPlot, areas, layers, rcLocations, rcColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by RC Location\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Organize data by RC location (collapse across areas and layers)
        rcData = cell(1, length(rcLocations));
        
        for rcIdx = 1:length(rcLocations)
            rcLoc = rcLocations{rcIdx};
            rcFilter = markerData.RCLocation == categorical({rcLoc});
            rcSubset = markerData(rcFilter, :);
            
            if height(rcSubset) > 0
                rcData{rcIdx} = rcSubset.PercentArea;
            end
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [100, 100, 600, 600]);
        
        % Plot boxplots
        plotMultiBoxplots(rcData, rcLocations, rcColorMap, sprintf('%s by RC Location', marker), 'RC Location', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_rc', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_rc/']);
        close(figHandle);
    end
end

%% Plot by Sex
function plotBySex(results, markersToPlot, areas, layers, sexValues, sexColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Sex\n');
    
    if isempty(sexValues)
        fprintf('No sex data available for plotting\n');
        return;
    end
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Check if Sex column exists
        if ~ismember('Sex', markerData.Properties.VariableNames)
            fprintf('Warning: No Sex column found for marker %s\n', marker);
            continue;
        end
        
        % Organize data by sex (collapse across areas, layers, RC locations)
        sexData = cell(1, length(sexValues));
        
        for sexIdx = 1:length(sexValues)
            sex = sexValues{sexIdx};
            sexFilter = markerData.Sex == categorical({sex});
            sexSubset = markerData(sexFilter, :);
            
            if height(sexSubset) > 0
                sexData{sexIdx} = sexSubset.PercentArea;
            end
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [100, 100, 600, 600]);
        
        % Plot boxplots
        plotMultiBoxplots(sexData, sexValues, sexColorMap, sprintf('%s by Sex', marker), 'Sex', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_sex', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_sex/']);
        close(figHandle);
    end
end

%% Plot by Area Within Each Layer (separate plot for each layer)
function plotByAreaWithinLayer(results, markersToPlot, areas, layers, areaColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Area within each Layer\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Create separate plots for each layer
        for layerIdx = 1:length(layers)
            layer = layers{layerIdx};
            
            % Filter data for this specific layer
            layerFilter = markerData.Layer == categorical({layer});
            layerData = markerData(layerFilter, :);
            
            if height(layerData) == 0
                fprintf('Warning: No data found for marker %s in layer %s\n', marker, layer);
                continue;
            end
            
            % Organize data by area within this layer
            areaData = cell(1, length(areas));
            
            for aIdx = 1:length(areas)
                area = areas{aIdx};
                areaFilter = layerData.Area == categorical({area});
                areaSubset = layerData(areaFilter, :);
                
                if height(areaSubset) > 0
                    areaData{aIdx} = areaSubset.PercentArea;
                end
            end
            
            % Check if we have any data for this layer
            hasData = any(~cellfun(@isempty, areaData));
            if ~hasData
                fprintf('Warning: No data found for any area in layer %s for marker %s\n', layer, marker);
                continue;
            end
            
            % Create figure for this layer
            figure;
            set(gcf, 'Position', [100, 100, 1000, 600]);
            
            % Plot boxplots
            plotMultiBoxplots(areaData, areas, areaColorMap, ...
                           sprintf('%s in Layer %s', marker, layer), ...
                           'Area', 'PercentArea');
            
            % Save figure
            figHandle = gcf;
            filename = sprintf('%s_%s_by_area', lower(strrep(marker, '-', '_')), lower(layer));
            saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_area_within_layer/']);
            close(figHandle);
            
            fprintf('Created boxplot for %s in %s (saved as %s)\n', marker, layer, filename);
        end
    end
end

%% Plot by Area and Layer
function plotByAreaLayer(results, markersToPlot, areas, layers, areaColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Area and Layer\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Organize data by area and layer
        areaLayerData = cell(length(areas), length(layers));
        groupLabels = {};
        
        groupIdx = 1;
        for aIdx = 1:length(areas)
            for lIdx = 1:length(layers)
                area = areas{aIdx};
                layer = layers{lIdx};
                
                areaFilter = markerData.Area == categorical({area});
                layerFilter = markerData.Layer == categorical({layer});
                subset = markerData(areaFilter & layerFilter, :);
                
                if height(subset) > 0
                    areaLayerData{aIdx, lIdx} = subset.PercentArea;
                end
                groupLabels{groupIdx} = sprintf('%s %s', area, layer);
                groupIdx = groupIdx + 1;
            end
        end
        
        % Flatten data for plotting
        flatData = cell(1, length(areas) * length(layers));
        colorMap = containers.Map();
        
        idx = 1;
        for aIdx = 1:length(areas)
            for lIdx = 1:length(layers)
                flatData{idx} = areaLayerData{aIdx, lIdx};
                colorMap(groupLabels{idx}) = areaColorMap(areas{aIdx});
                idx = idx + 1;
            end
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [50, 50, 1400, 600]);
        
        % Plot with area separators
        plotMultiBoxplotsWithSeparators(flatData, groupLabels, colorMap, areas, layers, ...
                                     sprintf('%s by Area and Layer', marker), 'Area & Layer', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_area_layer', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_area_layer/']);
        close(figHandle);
    end
end

%% Plot by Area and RC Location
function plotByAreaRC(results, markersToPlot, areas, rcLocations, areaColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Area and RC Location\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Check if RCLocation column exists
        if ~ismember('RCLocation', markerData.Properties.VariableNames)
            fprintf('Warning: No RCLocation column found for marker %s\n', marker);
            continue;
        end
        
        % Organize data by area and RC location
        areaRCData = cell(length(areas), length(rcLocations));
        groupLabels = {};
        
        groupIdx = 1;
        for aIdx = 1:length(areas)
            for rcIdx = 1:length(rcLocations)
                area = areas{aIdx};
                rcLoc = rcLocations{rcIdx};
                
                areaFilter = markerData.Area == categorical({area});
                rcFilter = markerData.RCLocation == categorical({rcLoc});
                subset = markerData(areaFilter & rcFilter, :);
                
                if height(subset) > 0
                    areaRCData{aIdx, rcIdx} = subset.PercentArea;
                end
                groupLabels{groupIdx} = sprintf('%s %s', area, rcLoc);
                groupIdx = groupIdx + 1;
            end
        end
        
        % Flatten data for plotting
        flatData = cell(1, length(areas) * length(rcLocations));
        colorMap = containers.Map();
        
        idx = 1;
        for aIdx = 1:length(areas)
            for rcIdx = 1:length(rcLocations)
                flatData{idx} = areaRCData{aIdx, rcIdx};
                colorMap(groupLabels{idx}) = areaColorMap(areas{aIdx});
                idx = idx + 1;
            end
        end
        
        % Create figure
        figure;
        set(gcf, 'Position', [50, 50, 1200, 600]);
        
        % Plot with area separators
        plotMultiBoxplotsWithRCSeparators(flatData, groupLabels, colorMap, areas, rcLocations, ...
                                         sprintf('%s by Area and RC Location', marker), 'Area & RC Location', 'PercentArea');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_area_rc', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_area_rc/']);
        close(figHandle);
    end
end

%% Plot by Area Within Each RC Location (separate plot for each RC location)
function plotByAreaWithinRC(results, markersToPlot, areas, rcLocations, areaColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Area within each RC Location\n');
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Check if RCLocation column exists
        if ~ismember('RCLocation', markerData.Properties.VariableNames)
            fprintf('Warning: No RCLocation column found for marker %s\n', marker);
            continue;
        end
        
        % Create separate plots for each RC location
        for rcIdx = 1:length(rcLocations)
            rcLoc = rcLocations{rcIdx};
            
            % Filter data for this specific RC location
            rcFilter = markerData.RCLocation == categorical({rcLoc});
            rcData = markerData(rcFilter, :);
            
            if height(rcData) == 0
                fprintf('Warning: No data found for marker %s in RC location %s\n', marker, rcLoc);
                continue;
            end
            
            % Organize data by area within this RC location
            areaData = cell(1, length(areas));
            
            for aIdx = 1:length(areas)
                area = areas{aIdx};
                areaFilter = rcData.Area == categorical({area});
                areaSubset = rcData(areaFilter, :);
                
                if height(areaSubset) > 0
                    areaData{aIdx} = areaSubset.PercentArea;
                end
            end
            
            % Check if we have any data for this RC location
            hasData = any(~cellfun(@isempty, areaData));
            if ~hasData
                fprintf('Warning: No data found for any area in RC location %s for marker %s\n', rcLoc, marker);
                continue;
            end
            
            % Create figure for this RC location
            figure;
            set(gcf, 'Position', [100, 100, 1000, 600]);
            
            % Plot boxplots
            plotMultiBoxplots(areaData, areas, areaColorMap, ...
                           sprintf('%s in %s Location', marker, rcLoc), ...
                           'Area', 'PercentArea');
            
            % Add sample size information to each boxplot
            hold on;
            for aIdx = 1:length(areaData)
                if ~isempty(areaData{aIdx})
                    n = length(areaData{aIdx});
                    % Add sample size text below each boxplot
                    text(aIdx, min(ylim) + 0.02*range(ylim), sprintf('n=%d', n), ...
                         'HorizontalAlignment', 'center', 'FontSize', 10, ...
                         'BackgroundColor', 'white', 'EdgeColor', 'black');
                end
            end
            hold off;
            
            % Save figure
            figHandle = gcf;
            filename = sprintf('%s_%s_by_area', lower(strrep(marker, '-', '_')), lower(rcLoc));
            saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_area_within_rc/']);
            close(figHandle);
            
            fprintf('Created boxplot for %s in %s location (saved as %s)\n', marker, rcLoc, filename);
        end
    end
end

%% Multi-Boxplot with RC Separators (similar to layer separators but for RC locations)
function plotMultiBoxplotsWithRCSeparators(dataCell, labels, colorMap, areas, rcLocations, titleStr, xLabel, yLabel)
    hold on;
    
    positions = 1:length(dataCell);
    
    % Prepare data for boxplot function
    allData = [];
    groupLabels = [];
    
    for i = 1:length(dataCell)
        data = dataCell{i};
        if ~isempty(data)
            allData = [allData; data(:)];
            groupLabels = [groupLabels; repmat(i, length(data), 1)];
        end
    end
    
    if ~isempty(allData)
        % Create boxplot
        h = boxplot(allData, groupLabels, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);  
        % Make median lines thicker (existing code) 
        medianLines = findobj(h, 'Tag', 'Median'); 
        set(medianLines, 'LineWidth', 3);  
        % Add mean markers ON TOP (plot after everything else)
        meanHandles = [];
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                meanVal = mean(data);
                h_mean = plot(i, meanVal, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', ...
                             'MarkerEdgeColor', 'white', 'LineWidth', 2);
                meanHandles = [meanHandles, h_mean];
            end
        end
        
        % Bring mean markers to front
        if ~isempty(meanHandles)
            uistack(meanHandles, 'top');
        end

        % Color the boxes according to colorMap
        boxes = findobj(h, 'Tag', 'Box');
        for i = 1:length(boxes)
            if i <= length(labels)
                if isKey(colorMap, labels{i})
                    patch(get(boxes(i), 'XData'), get(boxes(i), 'YData'), ...
                          colorMap(labels{i}), 'FaceAlpha', 0.7);
                end
            end
        end
        
        % Add individual data points with jitter
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                % Add jittered scatter points
                jitterAmount = 0.15;
                xJitter = (rand(length(data), 1) - 0.5) * jitterAmount;
                xPositions = positions(i) + xJitter;
                
                if isKey(colorMap, labels{i})
                    color = colorMap(labels{i});
                else
                    color = [0.5, 0.5, 0.5];
                end
                
                scatter(xPositions, data, 25, color, 'filled', ...
                       'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
            end
        end
    end
    
    % Add area separators (every 2 positions since we have 2 RC locations per area)
    nRCLocations = length(rcLocations);
    yLims = ylim;
    
    for areaIdx = 1:(length(areas)-1)
        separatorPos = areaIdx * nRCLocations + 0.5;
        line([separatorPos, separatorPos], yLims, 'Color', [0.5 0.5 0.5], ...
            'LineStyle', '--', 'LineWidth', 1);
    end
    
    % Add RC location labels at the top
    yMax = max(yLims);
    yRange = range(yLims);
    textY = yMax + 0.05 * yRange;
    
    for areaIdx = 1:length(areas)
        centerPos = (areaIdx - 1) * nRCLocations + (nRCLocations + 1) / 2;
        text(centerPos, textY, areas{areaIdx}, 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'FontSize', 12);
    end
    
    % Formatting
    title(titleStr, 'FontSize', 14, 'FontWeight', 'bold');
    xlabel(xLabel);
    ylabel(yLabel);
    set(gca, 'XTick', positions, 'XTickLabel', labels, 'XTickLabelRotation', 45);
    xlim([0.5, length(dataCell) + 0.5]);
    
    % Adjust y-limits to accommodate area labels
    ylim([min(yLims), textY + 0.02 * yRange]);
    
    grid on;
    hold off;
end


%% Plot by Age and Area (if Age data is available)
function plotByAgeArea(results, markersToPlot, areas, ages, areaColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Age and Area\n');
    
    if isempty(ages)
        fprintf('No age data available for plotting\n');
        return;
    end
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Check if Age column exists
        if ~ismember('Age', markerData.Properties.VariableNames)
            fprintf('Warning: No Age column found for marker %s\n', marker);
            continue;
        end
        
        % Create subplot grid (ages x areas)
        figure;
        set(gcf, 'Position', [50, 50, 300*length(areas), 200*length(ages)]);
        
        subplotIdx = 1;
        for ageIdx = 1:length(ages)
            for aIdx = 1:length(areas)
                age = ages(ageIdx);
                area = areas{aIdx};
                
                ageFilter = markerData.Age == age;
                areaFilter = markerData.Area == categorical({area});
                subset = markerData(ageFilter & areaFilter, :);
                
                subplot(length(ages), length(areas), subplotIdx);
                
                if height(subset) > 0
                    % Simple boxplot for individual age-area combinations
                    boxplot(subset.PercentArea, 'Colors', areaColorMap(area), ...
                           'Symbol', 'o', 'OutlierSize', 4);
                    hold on;
                    % Add individual points
                    scatter(ones(height(subset), 1) + 0.1*(rand(height(subset), 1)-0.5), ...
                           subset.PercentArea, 20, areaColorMap(area), 'filled', 'MarkerFaceAlpha', 0.6);
                end
                
                title(sprintf('%s\nAge %.1f', area, age));
                ylabel('PercentArea');
                set(gca, 'XTick', []);
                grid on;
                
                subplotIdx = subplotIdx + 1;
            end
        end
        
        sgtitle(sprintf('%s by Age and Area', marker), 'FontSize', 16, 'FontWeight', 'bold');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_age_area', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_age_area/']);
        close(figHandle);
    end
end

%% Plot by Age and Sex (if both are available)
function plotByAgeSex(results, markersToPlot, ages, sexValues, ageColorMap, outputPlotDir)
    fprintf('Creating boxplots organized by Age and Sex\n');
    
    if isempty(ages) || isempty(sexValues)
        fprintf('Age or sex data not available for plotting\n');
        return;
    end
    
    for markerIdx = 1:length(markersToPlot)
        marker = markersToPlot{markerIdx};
        markerFieldName = strrep(marker, '-', '_');
        
        if ~isfield(results, markerFieldName)
            continue;
        end
        
        markerData = results.(markerFieldName).data;
        
        % Check if Age and Sex columns exist
        if ~ismember('Age', markerData.Properties.VariableNames) || ~ismember('Sex', markerData.Properties.VariableNames)
            fprintf('Warning: Age or Sex column not found for marker %s\n', marker);
            continue;
        end
        
        % Create subplot grid (ages x sex)
        figure;
        set(gcf, 'Position', [50, 50, 300*length(sexValues), 250*length(ages)]);
        
        subplotIdx = 1;
        for ageIdx = 1:length(ages)
            for sexIdx = 1:length(sexValues)
                age = ages(ageIdx);
                sex = sexValues{sexIdx};
                
                ageFilter = markerData.Age == age;
                sexFilter = markerData.Sex == categorical({sex});
                subset = markerData(ageFilter & sexFilter, :);
                
                subplot(length(ages), length(sexValues), subplotIdx);
                
                if height(subset) > 0
                    % Get color for this age
                    if isKey(ageColorMap, age)
                        currentColor = ageColorMap(age);
                    else
                        currentColor = [0.5, 0.5, 0.5];  % Default gray
                    end
                    
                    % Simple boxplot for individual age-sex combinations
                    boxplot(subset.PercentArea, 'Colors', currentColor, ...
                           'Symbol', 'o', 'OutlierSize', 4);
                    hold on;
                    % Add individual points
                    scatter(ones(height(subset), 1) + 0.1*(rand(height(subset), 1)-0.5), ...
                           subset.PercentArea, 20, currentColor, 'filled', 'MarkerFaceAlpha', 0.6);
                end
                
                title(sprintf('%s\nAge %.1f', sex, age));
                ylabel('PercentArea');
                set(gca, 'XTick', []);
                grid on;
                
                subplotIdx = subplotIdx + 1;
            end
        end
        
        sgtitle(sprintf('%s by Age and Sex', marker), 'FontSize', 16, 'FontWeight', 'bold');
        
        % Save figure
        figHandle = gcf;
        filename = sprintf('%s_by_age_sex', lower(strrep(marker, '-', '_')));
        saveFigureWithName(figHandle, filename, [outputPlotDir, 'by_age_sex/']);
        close(figHandle);
    end
end

%% Multi-Boxplot Function (replaces violin plots)
function plotMultiBoxplots(dataCell, labels, colorMap, titleStr, xLabel, yLabel)
    hold on;
    
    positions = 1:length(dataCell);
    
    % Prepare data for boxplot function
    allData = [];
    groupLabels = [];
    
    for i = 1:length(dataCell)
        data = dataCell{i};
        if ~isempty(data)
            allData = [allData; data(:)];
            groupLabels = [groupLabels; repmat(i, length(data), 1)];
        end
    end
    
    if ~isempty(allData)
        % Create boxplot
        h = boxplot(allData, groupLabels, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);  
        % Make median lines thicker (existing code) 
        medianLines = findobj(h, 'Tag', 'Median'); 
        set(medianLines, 'LineWidth', 3);  
        % Add mean markers ON TOP (plot after everything else)
        meanHandles = [];
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                meanVal = mean(data);
                h_mean = plot(i, meanVal, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', ...
                             'MarkerEdgeColor', 'white', 'LineWidth', 2);
                meanHandles = [meanHandles, h_mean];
            end
        end
        
        % Bring mean markers to front
        if ~isempty(meanHandles)
            uistack(meanHandles, 'top');
        end
        
        % Color the boxes according to colorMap
        boxes = findobj(h, 'Tag', 'Box');
        for i = 1:length(boxes)
            if i <= length(labels)
                if isKey(colorMap, labels{i})
                    patch(get(boxes(i), 'XData'), get(boxes(i), 'YData'), ...
                          colorMap(labels{i}), 'FaceAlpha', 0.7);
                end
            end
        end
        
        % Add individual data points with jitter
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                % Add jittered scatter points
                jitterAmount = 0.15;
                xJitter = (rand(length(data), 1) - 0.5) * jitterAmount;
                xPositions = positions(i) + xJitter;
                
                if isKey(colorMap, labels{i})
                    color = colorMap(labels{i});
                else
                    color = [0.5, 0.5, 0.5];
                end
                
                scatter(xPositions, data, 25, color, 'filled', ...
                       'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
            end
        end
    end
    
    % Formatting
    title(titleStr, 'FontSize', 14, 'FontWeight', 'bold');
    xlabel(xLabel);
    ylabel(yLabel);
    set(gca, 'XTick', positions, 'XTickLabel', labels, 'XTickLabelRotation', 45);
    xlim([0.5, length(dataCell) + 0.5]);
    grid on;
    hold off;
end

%% Age-specific Multi-Boxplot Function (handles numerical age keys)
function plotMultiBoxplots_Age(dataCell, labels, ages, ageColorMap, titleStr, xLabel, yLabel)
    hold on;
    
    positions = 1:length(dataCell);
    
    % Prepare data for boxplot function
    allData = [];
    groupLabels = [];
    
    for i = 1:length(dataCell)
        data = dataCell{i};
        if ~isempty(data)
            allData = [allData; data(:)];
            groupLabels = [groupLabels; repmat(i, length(data), 1)];
        end
    end
    
    if ~isempty(allData)
        % Create boxplot
        h = boxplot(allData, groupLabels, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);  
        % Make median lines thicker (existing code) 
        medianLines = findobj(h, 'Tag', 'Median'); 
        set(medianLines, 'LineWidth', 3);  
        % Add mean markers ON TOP (plot after everything else)
        meanHandles = [];
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                meanVal = mean(data);
                h_mean = plot(i, meanVal, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', ...
                             'MarkerEdgeColor', 'white', 'LineWidth', 2);
                meanHandles = [meanHandles, h_mean];
            end
        end
        
        % Bring mean markers to front
        if ~isempty(meanHandles)
            uistack(meanHandles, 'top');
        end
        
        % Color the boxes according to ageColorMap
        boxes = findobj(h, 'Tag', 'Box');
        for i = 1:length(boxes)
            if i <= length(ages)
                age = ages(i);
                if isKey(ageColorMap, age)
                    patch(get(boxes(i), 'XData'), get(boxes(i), 'YData'), ...
                          ageColorMap(age), 'FaceAlpha', 0.7);
                end
            end
        end
        
        % Add individual data points with jitter
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                % Add jittered scatter points
                jitterAmount = 0.15;
                xJitter = (rand(length(data), 1) - 0.5) * jitterAmount;
                xPositions = positions(i) + xJitter;
                
                % Use numerical age value to look up color
                age = ages(i);
                if isKey(ageColorMap, age)
                    color = ageColorMap(age);
                else
                    color = [0.5, 0.5, 0.5];  % Default gray if age not found
                end
                
                scatter(xPositions, data, 25, color, 'filled', ...
                       'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
            end
        end
    end
    
    % Formatting
    title(titleStr, 'FontSize', 14, 'FontWeight', 'bold');
    xlabel(xLabel);
    ylabel(yLabel);
    set(gca, 'XTick', positions, 'XTickLabel', labels, 'XTickLabelRotation', 45);
    xlim([0.5, length(dataCell) + 0.5]);
    grid on;
    hold off;
end

%% Multi-Boxplot with Area Separators
function plotMultiBoxplotsWithSeparators(dataCell, labels, colorMap, areas, layers, titleStr, xLabel, yLabel)
    hold on;
    
    positions = 1:length(dataCell);
    
    % Prepare data for boxplot function
    allData = [];
    groupLabels = [];
    
    for i = 1:length(dataCell)
        data = dataCell{i};
        if ~isempty(data)
            allData = [allData; data(:)];
            groupLabels = [groupLabels; repmat(i, length(data), 1)];
        end
    end
    
    if ~isempty(allData)
        % Create boxplot
        h = boxplot(allData, groupLabels, 'Colors', 'k', 'Symbol', '', 'Widths', 0.6);  
        % Make median lines thicker (existing code) 
        medianLines = findobj(h, 'Tag', 'Median'); 
        set(medianLines, 'LineWidth', 3);  
        % Add mean markers ON TOP (plot after everything else)
        meanHandles = [];
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                meanVal = mean(data);
                h_mean = plot(i, meanVal, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', ...
                             'MarkerEdgeColor', 'white', 'LineWidth', 2);
                meanHandles = [meanHandles, h_mean];
            end
        end
        
        % Bring mean markers to front
        if ~isempty(meanHandles)
            uistack(meanHandles, 'top');
        end
        
        % Color the boxes according to colorMap
        boxes = findobj(h, 'Tag', 'Box');
        for i = 1:length(boxes)
            if i <= length(labels)
                if isKey(colorMap, labels{i})
                    patch(get(boxes(i), 'XData'), get(boxes(i), 'YData'), ...
                          colorMap(labels{i}), 'FaceAlpha', 0.7);
                end
            end
        end
        
        % Add individual data points with jitter
        for i = 1:length(dataCell)
            data = dataCell{i};
            if ~isempty(data)
                % Add jittered scatter points
                jitterAmount = 0.15;
                xJitter = (rand(length(data), 1) - 0.5) * jitterAmount;
                xPositions = positions(i) + xJitter;
                
                if isKey(colorMap, labels{i})
                    color = colorMap(labels{i});
                else
                    color = [0.5, 0.5, 0.5];
                end
                
                scatter(xPositions, data, 25, color, 'filled', ...
                       'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
            end
        end
    end
    
    % Add area separators
    nLayers = length(layers);
    yLims = ylim;
    
    for areaIdx = 1:(length(areas)-1)
        separatorPos = areaIdx * nLayers + 0.5;
        line([separatorPos, separatorPos], yLims, 'Color', [0.5 0.5 0.5], ...
            'LineStyle', '--', 'LineWidth', 1);
    end
    
    % Formatting
    title(titleStr, 'FontSize', 14, 'FontWeight', 'bold');
    xlabel(xLabel);
    ylabel(yLabel);
    set(gca, 'XTick', positions, 'XTickLabel', labels, 'XTickLabelRotation', 45);
    xlim([0.5, length(dataCell) + 0.5]);
    grid on;
    hold off;
end

%% Save function (from your script)
function saveFigureWithName(figHandle, baseName, outputDir)
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    
    fullPath = fullfile(outputDir, baseName);
    
    exportgraphics(figHandle, [fullPath,'.png'], 'Resolution',300);
    exportgraphics(figHandle, [fullPath, '.eps'],'Resolution', 300,'ContentType','vector');
    
    fprintf('Saved figure as %s.png and %s.eps\n', fullPath, fullPath);
end

%% Execute the plotting (add this to the end of the main script)
% Execute selected plotting modes
fprintf('Creating selected plot types...\n');

for i = 1:length(plotModesToRun)
    currentPlotMode = plotModesToRun{i};
    fprintf('\n--- Creating plots for mode: %s ---\n', currentPlotMode);
    
    plotDataByParameter(results, markersToPlot, currentPlotMode, areas, layers, ages, rcLocations, sexValues, ...
                       areaColorMap, layerColorMap, ageColorMap, rcColorMap, sexColorMap, outputPlotDir);
end
fprintf('\nBoxplot creation complete! Check the output directory: %s\n', outputPlotDir);

% Display summary of what was plotted
if ~isempty(areasToInclude)
    fprintf('Areas included: %s\n', strjoin(areasToInclude, ', '));
else
    fprintf('All areas included\n');
end
fprintf('Plot mode: %s\n', plotMode);
fprintf('Markers plotted: %s\n', strjoin(markersToPlot, ', '));