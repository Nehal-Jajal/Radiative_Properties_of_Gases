close; clear; clc;

%% Make nongray data
% LBL data
gasNameList = {'CO2','H2O','CH4','NH3','CO','NO','N2O','NO2'}; 
nX = [13;13;13;13;6;2;2;2]; % Number of concentration (X) for each gas

% Constants
wvnm_b = 50.0; % Minimum wavenumber (cm^-1)
wvnm_e = 30000.0; % Maximum wavenumber (cm^-1)
wvnmst = 0.02; % Wavenumber step (cm^-1)

% Include voigt profile
voigt = true;%true;

ipl = 1;

% Database Switches
HITRAN = 44;
HITEMP = 55;
db = HITRAN*ones(length(gasNameList),1);
db(1:2) = HITEMP; db(5) = HITEMP;

P = 1.0; % Total pressure (bar)
% Temperature Range
T = (300:100:3000)';
X = zeros(max(nX),length(gasNameList));
X(1:nX(1),1) = [(0:0.01:0.05) (0.1:0.05:0.2) (0.25:0.25:1.0)]'; % CO2
X(1:nX(2),2) = [(0:0.01:0.05) (0.1:0.05:0.2) (0.25:0.25:1.0)]'; % H2O
X(1:nX(3),3) = [(0:0.01:0.05) (0.1:0.05:0.2) (0.25:0.25:1.0)]'; % CH4
X(1:nX(4),4) = [(0:0.01:0.05) (0.1:0.05:0.2) (0.25:0.25:1.0)]'; % NH3
X(1:nX(5),5) = [0 0.01 0.05 0.1 0.25 0.5]'; % CO
X(1:nX(6),6) = [0 0.01]; % NO
X(1:nX(7),7) = [0 0.01]; % N2O
X(1:nX(8),8) = [0 0.01]; % NO2

%% Compute the LBL data and save .mat files
for ifg=9:length(gasNameList)
    if db(ifg) == HITRAN
        dbfile = strcat('hitran',gasNameList{ifg},'data.mat');
    elseif db(ifg) == HITEMP
        dbfile = strcat('hitemp',gasNameList{ifg},'data.mat');
    end
    if isfile(dbfile)
        load(dbfile,'data','lines');
        disp("Data loaded from saved mat file!");
        if ~exist('lines','var')
            lines = length(data);
        end
        disp(['Gas ', num2str(ifg), ', lines read: ', num2str(lines)]);
    else
        filename = getfilename(ifg,db(ifg));
        [data, lines] = Getdata(filename, wvnm_b, wvnm_e);
        disp(['Gas ', num2str(ifg), ', lines read: ', num2str(lines)]);
        save(dbfile,'data','lines','-v7.3');
        disp(['Data saved in file ',dbfile]);
    end

    for idX=2:nX(ifg)
        for idT=1:length(T)
            if db(ifg) == HITRAN
                gasFile = strcat('hitran_',gasNameList{ifg},...
                '_T_',num2str(T(idT)),...
                '_X_',num2str(X(idX,ifg)),...
                '.mat');
            elseif db(ifg) == HITEMP
                gasFile = strcat('hitemp_',gasNameList{ifg},...
                '_T_',num2str(T(idT)),...
                '_X_',num2str(X(idX,ifg)),...
                '.mat');
            end
            if isfile(gasFile)
                disp(strcat('Gas file-',gasFile,...
                    ' exists! Skipping parameter.'));
                continue;
            end
            [absc,wvnm,kplancksum,kpLBL]=makeLBL(ifg,db(ifg),...
                wvnm_b,wvnm_e,wvnmst,T(idT),X(idX,ifg),P,ipl,voigt,...
                data,lines);
            % Save data
            path = 'LBL';
            gasFile = fullfile(path,gasFile);
            save(gasFile,'absc','kplancksum','kpLBL',...
                'wvnm_b','wvnm_e','wvnmst',...
               '-v7.3');
        end
    end
end

%% Generate k-Distributions for the mixtures
% % Clear files generated in previous section
% clearvars absc wvnm kplancksum kpLBL gasFile dbfile data lines;
% % Load the wavenumber grid
% wvnm = (wvnm_b:wvnmst:wvnm_e)';
% mixtureStates = 0;
% % Temperatures to run for batch processing on OSC
% runT = 1;
% for idT = runT:runT%(runT+1)
%     for idXCO2 = 1:nX(1)
%         % Load the CO2 absorption data
%         co2absc = loadabsc('CO2',db(1),T(idT),X(idXCO2,1),P);
%         for idXH2O = 1:nX(2)
%             % Load the H2O absorption data
%             h2oabsc = loadabsc('H2O',db(2),T(idT),X(idXH2O,2),P);
%             for idXCH4 = 1:nX(3)
%                 % Load the CH4 absorption data
%                 ch4absc = loadabsc('CH4',db(3),T(idT),X(idXCH4,3),P);
%                 for idXNH3 = 1:nX(4)
%                     % Load the NH3 absorption data
%                     nh3absc = loadabsc('NH3',db(4),T(idT),X(idXNH3,4),P);
%                     for idXCO = 1:nX(5)
%                         % Load the CO absorption data
%                         coabsc = loadabsc('CO',db(5),T(idT),X(idXCO,5),P);
%                         for idXNO = 1:1%nX(6)
%                             % Load the NO absorption data
%                             noabsc = 0;%loadabsc('NO',db(6),T(idT),X(idXNO,6),P);
%                             for idXN2O = 1:1%nX(7)
%                                 % Load the N2O absorption data
%                                 n2oabsc = 0;%loadabsc('N2O',db(7),T(idT),X(idXN2O,7),P);
%                                 for idXNO2 = 1:1%nX(8)
%                                     % Load the NO2 absorption data
%                                     no2absc = 0;%loadabsc('NO2',db(8),T(idT),X(idXNO2,8),P);
% 
%                                     % Add the concentration of gases and ensure sum is less than equal to 1
%                                     xSum = X(idXCO2,1) + X(idXH2O,2) + ...
%                                         X(idXCH4,3) + X(idXNH3,4) + ...
%                                         X(idXCO,5) + X(idXNO,6) + ...
%                                         X(idXN2O,7) + X(idXNO2,8);
%                                     if xSum > 1.0000000001
%                                         % disp('Concentration sum exceeds 1.0! Skipping parameter.');
%                                         % disp(strcat('T:',num2str(T(idT)),...
%                                         %     ', CO2:',num2str(X(idXCO2,1)),...
%                                         %     ', H2O:',num2str(X(idXH2O,2)),...
%                                         %     ', CH4:',num2str(X(idXCH4,3)),...
%                                         %     ', NH3:',num2str(X(idXNH3,4)),...
%                                         %     ', CO:',num2str(X(idXCO,5)),...
%                                         %     ', NO:',num2str(X(idXNO,6)),...
%                                         %     ', N2O:',num2str(X(idXN2O,7)),...
%                                         %     ', NO2:',num2str(X(idXNO2,8))));
%                                         continue;
%                                     elseif xSum < 1e-10
%                                         % disp('No gas present! Skipping parameter.');
%                                         % disp(strcat('T:',num2str(T(idT)),...
%                                         %     ', CO2:',num2str(X(idXCO2,1)),...
%                                         %     ', H2O:',num2str(X(idXH2O,2)),...
%                                         %     ', CH4:',num2str(X(idXCH4,3)),...
%                                         %     ', NH3:',num2str(X(idXNH3,4)),...
%                                         %     ', CO:',num2str(X(idXCO,5)),...
%                                         %     ', NO:',num2str(X(idXNO,6)),...
%                                         %     ', N2O:',num2str(X(idXN2O,7)),...
%                                         %     ', NO2:',num2str(X(idXNO2,8))));
%                                         continue;
%                                     end
%                                     mixtureStates = mixtureStates+1;
% 
%                                     % Generate the k-distribution
%                                     kdistFile = strcat('kdist_T_',num2str(T(idT)),...
%                                         '_CO2_',num2str(X(idXCO2,1)),...
%                                         '_H2O_',num2str(X(idXH2O,2)),...
%                                         '_CH4_',num2str(X(idXCH4,3)),...
%                                         '_NH3_',num2str(X(idXNH3,4)),...
%                                         '_CO_',num2str(X(idXCO,5)),...
%                                         '_NO_',num2str(X(idXNO,6)),...
%                                         '_N2O_',num2str(X(idXN2O,7)),...
%                                         '_NO2_',num2str(X(idXNO2,8)),...
%                                         '.mat');
%                                     path=fullfile('kdistributions',...
%                                         strcat('T_',num2str(T(idT))));
%                                     kdistFile = fullfile(path, kdistFile);
%                                     if isfile(kdistFile)
%                                         disp(strcat('k-dist file-',kdistFile,...
%                                             ' exists! Skipping parameter.'));
%                                         continue;
%                                     end
% 
%                                     % Combine all absorption data
%                                     absc = co2absc + h2oabsc + ch4absc + ...
%                                         nh3absc + coabsc + noabsc + n2oabsc + no2absc;
% 
%                                     % Throw error if absc is zero
%                                     if absc == 0
%                                         disp(strcat('WARNING! k-dist file-',kdistFile,...
%                                             ' has zero absc! Skipping parameter.'));
%                                         continue;
%                                     end
% 
%                                     % Compute the Planck mean absorption coefficient
%                                     kpLBL = getPlanckMeanAbs(absc, wvnm, wvnmst, T(idT));
% 
%                                     % Make k-Distribution
%                                     number = length(absc);
%                                     [k,gg,~,kplanckfsk]=kdist(absc,wvnm,wvnmst,number,...
%                                         T(idT),T(1),T(end),length(T),...
%                                         ipl,kpLBL);
%                                     % Save k-distribution data
%                                     save(kdistFile,'k','gg','kplanckfsk',...
%                                         'kpLBL','-v7.3');
%                                 end
%                             end
%                         end
%                     end
%                 end
%             end
%         end
%     end
% end
% disp(strcat('Mixture states processed - ',num2str(mixtureStates)));

%% Generate FSCK (k*) data for specified quadrature points
% Quadrature points
[gq,wq] = quadgen2(false,32,2);

for idTref = 1:length(T)

    % Reference temperature
    Tref = T(idTref); % Reference temperature (K)
    % Open binary file with Tref name to save k* data
    path = 'fsck';
    fsckFile = fullfile(path, strcat('fsck_Tref_',num2str(Tref),'.bin'));
    if isfile(fsckFile)
        disp(strcat('FSCK reference file-',fsckFile,...
            ' exists! Skipping parameter.'));
        continue;
    end

    disp(strcat('Creating FSCK reference file -',fsckFile));
    fileID = fopen(fsckFile,'w');

    mixtureStates = 0;
    % Loop over temperatures and concentrations
    for idT = 1:length(T)
        for idXCO2 = 1:nX(1)
            for idXH2O = 1:nX(2)
                for idXCH4 = 1:nX(3)
                    for idXNH3 = 1:nX(4)
                        for idXCO = 1:nX(5)
                            for idXNO = 1:1%nX(6)
                                for idXN2O = 1:1%nX(7)
                                    for idXNO2 = 1:1%nX(8)
                                        % Add the concentration of gases and ensure sum is less than equal to 1
                                        xSum = X(idXCO2,1) + X(idXH2O,2) + ...
                                            X(idXCH4,3) + X(idXNH3,4) + ...
                                            X(idXCO,5) + X(idXNO,6) + ...
                                            X(idXN2O,7) + X(idXNO2,8);
                                        if xSum > 1.0000000001
                                            %disp('Concentration sum exceeds 1.0! Skipping parameter.');
                                            continue;
                                        elseif xSum < 1e-10
                                            %disp('No gas present! Skipping parameter.');
                                            continue;
                                        end
                                        mixtureStates = mixtureStates+1;

                                        % Load the k-distribution data
                                        kdistFile = strcat('kdist_T_',num2str(T(idT)),...
                                            '_CO2_',num2str(X(idXCO2,1)),...
                                            '_H2O_',num2str(X(idXH2O,2)),...
                                            '_CH4_',num2str(X(idXCH4,3)),...
                                            '_NH3_',num2str(X(idXNH3,4)),...
                                            '_CO_',num2str(X(idXCO,5)),...
                                            '_NO_',num2str(X(idXNO,6)),...
                                            '_N2O_',num2str(X(idXN2O,7)),...
                                            '_NO2_',num2str(X(idXNO2,8)),...
                                            '.mat');
                                        path=fullfile('kdistributions',...
                                            strcat('T_',num2str(T(idT))));
                                        kdistFile = fullfile(path, kdistFile);
                                        if isfile(kdistFile)
                                            load(kdistFile,'k','gg');
                                        else
                                            disp(strcat('k-dist file-',kdistFile,...
                                                ' does not exist! Skipping parameter.'));
                                            continue;
                                        end

                                        kstate = k;
                                        ggstate = gg';
                                        clear k gg;

                                        % Load the k-distribution for reference temperature
                                        refKdistFile = strcat('kdist_T_',num2str(Tref),...
                                            '_CO2_',num2str(X(idXCO2,1)),...
                                            '_H2O_',num2str(X(idXH2O,2)),...
                                            '_CH4_',num2str(X(idXCH4,3)),...
                                            '_NH3_',num2str(X(idXNH3,4)),...
                                            '_CO_',num2str(X(idXCO,5)),...
                                            '_NO_',num2str(X(idXNO,6)),...
                                            '_N2O_',num2str(X(idXN2O,7)),...
                                            '_NO2_',num2str(X(idXNO2,8)),...
                                            '.mat');
                                        path=fullfile('kdistributions',...
                                            strcat('T_',num2str(Tref)));
                                        refKdistFile = fullfile(path, refKdistFile);
                                        if isfile(refKdistFile)
                                            load(refKdistFile,'k','gg');
                                        else
                                            disp(strcat('Reference k-dist file-',refKdistFile,...
                                                ' does not exist! Skipping parameter.'));
                                            continue;
                                        end

                                        kref = k;
                                        ggref = gg';
                                        clear k gg;

                                        % Compute the correlated k* values
                                        k1 = kref; g1 = ggref(:,idTref);
                                        % Trim k1 and g1 to remove
                                        % redundant g values for small k
                                        g1First = find(g1==g1(1),1,'last');         
                                        k1 = k1(g1First:end); g1 = g1(g1First:end);
                                        [g1,uids] = unique(g1); k1 = k1(uids);
                                        k1q = interp1(g1,k1,gq,'linear','extrap');

                                        k2 = kref; g2 = ggref(:,idT);
                                        % Trim k2 and g2 to remove
                                        % redundant g values for small k
                                        g2First = find(g2==g2(1),1,'last');
                                        k2 = k2(g2First:end); g2 = g2(g2First:end);
                                        [g2,uids] = unique(g2); k2 = k2(uids);

                                        k3 = kstate; g3 = ggstate(:,idT);
                                        % Trim k3 and g3 to remove
                                        % redundant g values for small k
                                        g3First = find(g3==g3(1),1,'last');
                                        k3 = k3(g3First:end); g3 = g3(g3First:end);
                                        [g3,uids] = unique(g3); k3 = k3(uids);

                                        kstar = correlatedKstarMethod4(k1q,k2,k3,gq,g2,g3);
                                        % Save the FSCK data
                                        fwrite(fileID,kstar,'float32');
                                        % Clear variables
                                        clear kstate ggstate;
                                        clear kref ggref;
                                        clear k1 k2 k3 g1 g2 g3 k1q kstar;
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
    fclose(fileID);
    disp(strcat('FSCK reference file completed - ',fsckFile));
    disp(strcat('Mixture states processed - ',num2str(mixtureStates)));
end

%% Write out files with the names of all the k-distribution files
% mixtureStates = 0;
% for idT = 1:length(T)%(runT+1)
%     textFile = strcat('file_list_',num2str(T(idT)),'.txt');
%     fID = fopen(textFile,'w');
%     for idXCO2 = 1:nX(1)
%         for idXH2O = 1:nX(2)
%             for idXCH4 = 1:nX(3)
%                 for idXNH3 = 1:nX(4)
%                     for idXCO = 1:nX(5)
%                         for idXNO = 1:1%nX(6)
%                             for idXN2O = 1:1%nX(7)                                
%                                 for idXNO2 = 1:1%nX(8)                          
%                                     % Add the concentration of gases and ensure sum is less than equal to 1
%                                     xSum = X(idXCO2,1) + X(idXH2O,2) + ...
%                                         X(idXCH4,3) + X(idXNH3,4) + ...
%                                         X(idXCO,5) + X(idXNO,6) + ...
%                                         X(idXN2O,7) + X(idXNO2,8);
%                                     if xSum > 1.0
%                                         continue;
%                                     elseif xSum < 1e-10
%                                         continue;
%                                     end
%                                     mixtureStates = mixtureStates+1;
% 
%                                     % Generate the k-distribution
%                                     kdistFile = strcat('kdist_T_',num2str(T(idT)),...
%                                         '_CO2_',num2str(X(idXCO2,1)),...
%                                         '_H2O_',num2str(X(idXH2O,2)),...
%                                         '_CH4_',num2str(X(idXCH4,3)),...
%                                         '_NH3_',num2str(X(idXNH3,4)),...
%                                         '_CO_',num2str(X(idXCO,5)),...
%                                         '_NO_',num2str(X(idXNO,6)),...
%                                         '_N2O_',num2str(X(idXN2O,7)),...
%                                         '_NO2_',num2str(X(idXNO2,8)),...
%                                         '.mat');
% 
%                                     fprintf(fID,'%s\n',kdistFile);
%                                 end
%                             end
%                         end
%                     end
%                 end
%             end
%         end
%     end
%     fclose(fID);
% end

%% Functions
function absc = loadabsc(gasName,db,T,X,P)
    % Database Switches
    HITRAN = 44;
    HITEMP = 55;
    if db == HITRAN
        dbname = 'hitran';
    elseif db == HITEMP
        dbname = 'hitemp';
    else
        disp('Database not supported!')
    end

    path = 'LBL';
    file = strcat(dbname,'_',gasName,'_T_',num2str(T),...
        '_X_',num2str(X),'.mat');
    file = fullfile(path,file);
    if isfile(file)
        load(file,'absc');
        % Scale by pressure and concentration
        absc = P*X*absc;
    else
        absc = 0;
        disp(strcat('File not found - ',file));
    end
end









