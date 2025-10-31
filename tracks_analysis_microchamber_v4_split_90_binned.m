% Goal:  calculate the chemotactic index for each cell in a microchamber video
% Written by Lauren Hein, 2022 for underagarose
% Adjusted by Sam Collie for microchamber analysis

% clear the workspace and the command window
clear
clc

close all;
clc;
clearvars;
%%%%%%%%%%%%%%%%%%%%%%%%%%%% Saving Directory and File Output Names %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\
% 
% The following code finds all the data files in the folder specified with 
% the ending name pattern of '*spots.csv'
% Set the starting folder where your files are stored 
prompt1 = 'Please indicate the folder where your data is stored.' %#ok<NOPTS> 
startingFolder = uigetdir();

% Put out an error message if the user cancels
if startingFolder == 0
    errorMessage = sprintf('Please specify a new folder.', startingFolder);
    uiwait(warndlg(errorMessage));
    startingFolder = uigetdir(); % Ask for a new one.
    if startingFolder == 0
         % User clicked Cancel
         return;
    end
end


% Get a list of all files in the folder with the desired file name pattern.
filePattern = fullfile(startingFolder, '*spots.csv'); % Change to whatever pattern you need.
theFiles = dir(filePattern);
%Loop through each text file in the folder
for k = 1 : length(theFiles)
    baseFileName = theFiles(k).name;
    fullFileName = fullfile(theFiles(k).folder, baseFileName);
    fprintf(1, 'Now reading %s\n', fullFileName);
% Remove characters after 'um' in file name. This will be used to create
% an additional column containing the name of the condition. This needs to
% be adjusted based on the names of your files
conditionName = eraseBetween(baseFileName, "um", ".csv");
condition = extractBefore(conditionName, '.csv');
% Get the file name without the extension
[~, baseNameNoExt, ~] = fileparts(baseFileName);
%reading your text file and saving the matrix
data = readmatrix(fullFileName);
%this is the pattern that you want to save the text files with 
baseFileName = sprintf('%s_results_split90.csv', baseNameNoExt);
%this is where the text files will be exported to (your starting folder)
organized_dataset_save = fullfile(theFiles(k).folder, baseFileName);
%Getting rid of all the data columns we do not need 
data(:,[1:2,4,7,9:20])=[];
data(1,:)=[];
%reorganizing the columns so that column 2 = unique cell id; column 3 =
% frames; column 4 = x values; and column 5 = y values
data = data(:,[1 4 2 3]);
% remove rows that contain NaN/missing values
data = rmmissing(data);
% remove rows of cells for which there is only one data point. We do this  
% because this causes a bug with time interval calculations
for k = 1 : (length(data)-1)
    c_id = data(k,1);
    one_check = data((data(:,1)==c_id),1);
    if length(one_check) < 2
        data(k,:) = [];
    end
end
% sort rows based on column 2 (cellID)
data=sortrows(data,1);


% create two matrices to work on below. one which will hold data from the 
% cells migrating 90um or more (all cells which see the constriction point)
% and another matrix to hold cells migratin 90 um or more (all cells which
% pass the constriction point)
data_90plus = data;
data_90 = data;

% sort rows based on cell id for both datasets
data2_90 = sortrows(data_90, 1);
data2_90plus = sortrows(data_90plus, 1);

% create a logical index to remove all rows of the data2_90 matrix that
% contain y-values greater than 90um. This allows the analysis of cells
% migration before they pass the constriction. Do the same for the
% data2_90plus matrix except remove rows which contain y-values less than 90plus
LI90 = data2_90(:,4) > 90;
data2_90(LI90,:) = [];
LI90plus = data2_90plus(:,4) < 90;
data2_90plus(LI90plus,:) = [];

% FIRST: Calculate information for Data 90 than 90plus microns
% number of tracks/cell IDs in file (must add 1 because initial track index is 0)
n_90 = max(data2_90(:, 1)) + 1;
% number of rows in file
l_90 = length(data2_90);

% rescale matrix such that all tracks start at an imaginary origin of (0,0)
% set up new matrix (data3) with cell id and track number and zeros for columns 3
% and 4
data3_90 = [];

% create outputs matrix to hold calculated values
outputs = [];

% create outputs_label matrix to hold the labels for the final tracks i.e.
% either a track before or after 90
outputs_label = string(zeros(length(data),1));

% create a variable to track how many cells have been analyzed 
tc = 0;

% create a logical matrix to track which cells get stuck at 110
outputs_halt = zeros(length(data),1);

%%%%%%%%% this is a series of nested loops that take all the info for one
%%%%%%%%% cell id, determine if the cell has traveled for longer than the 
%%%%%%%%% desired threshold, normalize it to (0,0), plots the data, and
%%%%%%%%% calculates the XFMI, accumulated distance, speed, and Euclidian
%%%%%%%%% distance
% loop through all track number 
for i = 0:(n_90-1)
    % set/reset group variable to 0
    group = 0;
    % set/reset adjusted position to 0
    adjusted_pos = 0;
    % set/reset counter to 1
    cc = 1;
    

    % run a for loop to cycle through every row of the data2 matrix, which
    % contains the data sorted by cell id
    for j = 1:l_90
            % determine if each row belongs to the current cell ID (i)
            if data2_90(j, 1) == i
                % assign cell id and track slice to new temporary matrix
                group(cc, 1) = data2_90(j, 1);
                group(cc, 2) = data2_90(j, 2);
                % assign x value of track
                group(cc, 3) = data2_90(j, 3);
                % assign y value of track
                group(cc, 4) = data2_90(j, 4);
                % update counter variable in order to save next data point to a
                % new row of the matrix (group)
                cc = cc + 1;
            end
    end
    
    % determine the dimensions of the group matrix
    % the size command returns (rows, columns) of a matrix
    s = size(group);
    % the number of rows (length) is equal to the first value of (size)
    lg = s(1);
    
            % calculate the accumulated distance the cell traveled by summing 
            % the distance between each data point
            % set/reset accumulated distance variable to 0
            acc_dist_90 = 0;
            % loop through the adjusted position matrix for this cell ID
            for z = 1:(lg-1)
                % assign x1 and y1
                x1 = group(z, 3);
                y1 = group(z, 4);
                % assign the next point as x2 and y2
                x2 = group((z+1), 3);
                y2 = group((z+1), 4);
                % use the distance formula to calculate the distance between
                % two points
                dist = sqrt((x2 - x1)^2 + (y2 - y1)^2);
                % add the distance calculated to the accumulated distance
                % variable
                acc_dist_90 = acc_dist_90 + dist;
            end
    
    max_group = max(group);        

    % filter out tracks in which data is unassigned for. if the accumulated
    % distance is greater than 10 then the code will continue through
    % this if statement and calculate the metrics of interest.  If it
    % does not meet the criteria, it will exit this if statement
    % and go back to line 71
    if acc_dist_90 > 10 && group(1,4) < 60
        % add group position matrix for this particular track to a new
        % combined data vector
        data3_90 = vertcat(data3_90, group);

        % plot all data that has been rescaled to start at the origin
        % plot(adjusted_pos(:, 3), (adjusted_pos(:, 4)))
        % hold on
        
        
        %%%%%%%%%% calculate YFMI for each cell
        % calcualte XFMI using accumulated distance and final y
        % position
        y_final_90 = group(lg, 4);
        adj_y_final_90 = y_final_90 - group(1,4);
        YFMI_90 = adj_y_final_90 / acc_dist_90;
            % if the cell does not travel, the accumulated distance will be
            % equal to 0, resulting in an YFMI of NaN.  If this is the
            % case, change the YFMI to zero because the cell did not
            % chemotax in any direction
            if isnan(YFMI_90) == 1
                % change value to 0
                YFMI_90 = 0;
            end
            
        % calculate total time the cell traveled
        % determine the first slice in which the cell appeared (first row,
        % second column of "group" matrix)
        slice_initial = group(1, 2);
        % determine the last slice in which the cell appeared (first row,
        % last column of "group" matrix)
        slice_final = group(lg, 2);
        % calculate the difference between the first and last slices
        % converting from seconds to minutes
        slice_lapse = (slice_final - slice_initial)/60;
        
        % calculate average speed in um/min (total time the cell traveled
        % is calculated earlier in the code to determine which tracks to
        % include based on time of track; accumulated distance is also
        % calculated earlier)
        speed_90 = (acc_dist_90 / slice_lapse);

        % calculate acceleration by dividing speed by time again
        accel_90 = (speed_90 / slice_lapse);
        

        % calculate the Euclidian distance 
        x_final = group(lg, 3);
        % use the distance formula to calculate the distance between the
        % final and initial points of the cell
        Euc_dist_90 = sqrt((x_final - group(1,3))^2 + (y_final_90 - group(1,4))^2);
        
        % calculate Directedness based on accumulated and euclidean
        % distance for each cell
        direct_90 = (Euc_dist_90/acc_dist_90);

        % add cell number, YFMI, speed, and accumulated distance
        % to temporary cell output matrix
        cell_outputs = [group(1, 1) YFMI_90 speed_90 accel_90 acc_dist_90 Euc_dist_90 direct_90];
        
        % add one to the track counter
        tc = tc + 1;

        % append cell track number, XFMI, speed, and accumulated distance
        % to outputs summary matrix
        outputs = vertcat(outputs, cell_outputs);
        
        % assign minus90 label to the cell
        outputs_label(tc,1) = 'minus90';
    
    end
    % repeat back to line 71 to continue loop for next cell ID/track number
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% NOW Perform the same calculations with the data from cells as they travel
% past the 100um point. Only perform these calculations if there are any 
% tracks that proceed past 100um, otherwise assign zeros to the 90plus matrix
if isempty(data2_90plus) == false

    % number of tracks/cell IDs in file (must add 1 because initial track index is 0)
    n_90plus = max(data2_90plus(:, 1)) + 1;
    % number of rows in file
    l_90plus = length(data2_90plus);
    
    % rescale matrix such that all tracks start at an imaginary origin of (0,0)
    % set up new matrix (data3) with cell id and track number and zeros for columns 3
    % and 4
    data3_90plus = [];
    
    %%%%%%%%% this is a series of nested loops that take all the info for one
    %%%%%%%%% cell id, determine if the cell has traveled for longer than the 
    %%%%%%%%% desired threshold, normalize it to (0,0), plots the data, and
    %%%%%%%%% calculates the XFMI, accumulated distance, speed, and Euclidian
    %%%%%%%%% distance
    % loop through all track number 
    for i = 0:(n_90plus-1)
        % set/reset group variable to 0
        group = 0;
        % set/reset adjusted position to 0
        adjusted_pos = 0;
        % set/reset counter to 1
        cc = 1;
        
    
        % run a for loop to cycle through every row of the data2_90plus matrix, which
        % contains the data sorted by cell id
        for j = 1:l_90plus
                % determine if each row belongs to the current cell ID (i)
                if data2_90plus(j, 1) == i
                    % assign cell id and track slice to new temporary matrix
                    group(cc, 1) = data2_90plus(j, 1);
                    group(cc, 2) = data2_90plus(j, 2);
                    % assign x value of track
                    group(cc, 3) = data2_90plus(j, 3);
                    % assign y value of track
                    group(cc, 4) = data2_90plus(j, 4);
                    % update counter variable in order to save next data point to a
                    % new row of the matrix (group)
                    cc = cc + 1;
                end
        end
        
        % determine the dimensions of the group matrix
        % the size command returns (rows, columns) of a matrix
        s = size(group);
        % the number of rows (length) is equal to the first value of (size)
        lg = s(1);
        
                % calculate the accumulated distance the cell traveled by summing 
                % the distance between each data point
                % set/reset accumulated distance variable to 0
                acc_dist_90plus = 0;
                % loop through the adjusted position matrix for this cell ID
                for z = 1:(lg-1)
                    % assign x1 and y1
                    x1 = group(z, 3);
                    y1 = group(z, 4);
                    % assign the next point as x2 and y2
                    x2 = group((z+1), 3);
                    y2 = group((z+1), 4);
                    % use the distance formula to calculate the distance between
                    % two points
                    dist = sqrt((x2 - x1)^2 + (y2 - y1)^2);
                    % add the distance calculated to the accumulated distance
                    % variable
                    acc_dist_90plus = acc_dist_90plus + dist;
                end
        
        max_group = max(group);

        % filter out tracks in which data is unassigned for. if the accumulated
        % distance is greater than 20 then the code will continue through
        % this if statement and calculate the metrics of interest.  If it
        % does not meet the criteria, it will exit this if statement
        % and go back to line 71
        if acc_dist_90plus > 10 
            
            % add group position matrix for this particular track to a new
            % combined data vector
            data3_90plus = vertcat(data3_90plus, group);
            
            
            %%%%%%%%%% calculate YFMI for each cell
            % calcualte XFMI using accumulated distance and final y
            % position adjusting this value by the first y value
            y_final_90plus = group(lg, 4);
            adj_y_final_90plus = y_final_90plus - group(1,4);
            YFMI_90plus = adj_y_final_90plus / acc_dist_90plus;
                % if the cell does not travel, the accumulated distance will be
                % equal to 0, resulting in an XFMI of NaN.  If this is the
                % case, change the XFMI to zero because the cell did not
                % chemotax in any direction
                if isnan(YFMI_90plus) == 1
                    % change value to 0
                    YFMI_90plus = 0;
                end
                
            % calculate total time the cell traveled
            % determine the first slice in which the cell appeared (first row,
            % second column of "group" matrix)
            slice_initial = group(1, 2);
            % determine the last slice in which the cell appeared (first row,
            % last column of "group" matrix)
            slice_final = group(lg, 2);
            % calculate the difference between the first and last slices
            % and convert to um/min
            slice_lapse = (slice_final - slice_initial)/60;
    
            % calculate average speed in um/sec (total time the cell traveled
            % is calculated earlier in the code to determine which tracks to
            % include based on time of track; accumulated distance is also
            % calculated earlier) 
            speed_90plus = (acc_dist_90plus / slice_lapse);
            
            % and calculate acceleration by dividing speed by time again
            accel_90plus = (speed_90plus / slice_lapse);

            % calculate the Euclidian distance 
            x_final = group(lg, 3);
            % use the distance formula to calculate the distance between the
            % final and initial points of the cell
            Euc_dist_90plus = sqrt((x_final - group(1,3))^2 + (y_final_90plus - group(1,4))^2);
            
            % calculate Directedness based on accumulated and euclidean
            % distance for each cell
            direct_90plus = (Euc_dist_90plus/acc_dist_90plus);
    
            
            % add cell number, YFMI, speed, and accumulated distance
            % to temporary cell output matrix
            cell_outputs = [group(1, 1) YFMI_90plus speed_90plus accel_90plus acc_dist_90plus Euc_dist_90plus direct_90plus];
            
            % append cell track number, XFMI, speed, and accumulated distance
            % to outputs summary matrix
            outputs = vertcat(outputs, cell_outputs);
            
            % add one to the track counter
            tc = tc + 1;
            
            % assign 90 plus label to the cell
            outputs_label(tc,1) = '90plus';
            
            if y_final_90plus < 110
                outputs_halt(tc,1) = 1;
            end
            
        end
        % repeat back to line 71 to continue loop for next cell ID/track number
    end
else
    outputs = vertcat(outputs, zeros(6));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Finally, output the averages and export the data into excel files

% % specify the starting folder as the output folder
output_file = append(startingFolder,'\', baseFileName); 

% remove all 0's from the outputs label matrix
outputs_label((tc+1):end,:) = [];

% remove all 0's from the outputs halt matrix
outputs_halt((tc+1):end,:) = [];

% export the outputs table to an Excel spreadsheet
% add labels to the the columns in the outputs file
outputs_labeled = array2table(outputs, 'VariableNames', {'cell ID', 'YFMI', ...
    'Speed (um/min)','Acceleration (um/min^2)', 'Accumulated Distance (um)', 'Euclidian distance (um)', ...
    'Directionality'});
outputs_labeled.Label = outputs_label;
outputs_labeled.Halt = outputs_halt;
outputs_labeled.Condition = repmat(string(condition), tc, 1);
writetable(outputs_labeled, output_file);
end