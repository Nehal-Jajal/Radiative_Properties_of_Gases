function [data, numLines] = Getdata(filename, wvnm_b, wvnm_e)
% Function to read data from a file and filter based on conditions
% Inputs:
%   lu       - File identifier (already opened file)
%   wvnm_b   - Minimum wavenumber to consider
%   wvnm_e   - Maximum wavenumber to consider
% Outputs:
%   data     - Matrix containing the filtered data
%   numLines - Number of valid lines read

% Initialize variables
rows = 1.2e8;
data = zeros(rows, 6); % Preallocate for performance
numLines = 0;
    
for nid=1:length(filename)
    lu = fopen(filename(nid),'r');
    if lu < 0
        disp('Invalid file name!');
    end
    disp(strcat('File opened - ',filename(nid)));
    % Read data line by line
    while ~feof(lu)
        % Read a line of data
        line = fgetl(lu);
        if isempty(line) || line(1) == '!'
            continue; % Skip empty lines or comments
        end
        
        % Parse the line based on the format
        %parsed = sscanf(line(4:55), '%f %e %e %f %f %f');
        parsed = sscanf(line(4:45), '%f %e %e %f %f');

        % Apply filters
        wavenumber = sscanf(line(4:15), '%f'); %parsed(1);
        if wavenumber < wvnm_b-250
            continue; % Skip if wavenumber is below the minimum
        end
        if wavenumber > wvnm_e+250
            numLines = numLines-1;
            break; % Stop reading if wavenumber exceeds the maximum
        end
        
        % Append valid data to the output
        numLines = numLines + 1;
        
        % Extract values
        %dummy1 = parsed(1); (Taken care of in line(4:end) statement)
        %data(numLines,1) = parsed(1);
        data(numLines,1) = sscanf(line(4:15), '%f');
        %data(numLines,2) = parsed(2);
        data(numLines,2) = sscanf(line(16:25), '%f');
        %dummy2 = parsed(3);
        %data(numLines,3) = parsed(4);
        data(numLines,3) = sscanf(line(36:40), '%f');
        %data(numLines,4) = parsed(5);
        data(numLines,4) = sscanf(line(41:45), '%f');
        %data(numLines,5) = parsed(6);
        data(numLines,5) = sscanf(line(46:55), '%f');
        data(numLines,6) = sscanf(line(56:59), '%f');%parsed(7);
        
        if data(numLines,5) < 0.0
            data(numLines,5) = 0.0; % Set to 0 if negative
            fprintf('E"<0 at %.6f\n', wavenumber);
        end
        if data(numLines,4) < 1.0e-5
            data(numLines,4) = 5.0 * data(numLines,3); % Adjust b_self if too small
            fprintf('Self broadening < 1e-5 at %.6f\n', wavenumber);
        end
    end
    fclose(lu);
end
data = data(1:numLines,:);
end