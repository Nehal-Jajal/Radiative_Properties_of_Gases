function [absc,wvnm,kplancksum,kpLBL]=makeLBL(ifg,database,...
    wvnm_b,wvnm_e,wvnmst,...
    Tref,x,P,ipl,voigt_pfl,...
    data,lines)
%% Setup constants and parameters for absorption coefficient calculation
% Standard pressure (bar)
P0 = 1.0; 
% Pressure in atm
patm = P / 1.01325;
% Standard temperature (K)
T0 = 296.0; 

% Radiation Constants
c1 = 3.7419e-12; % First radiation constant (W·cm^2)
c2 = 1.4388; % Second radiation constant (cm·K)
sigma = 5.67e-12; % Stefan-Boltzmann constant (W·cm^-2·K^-4)
hhh = 6.626076e-34; % Planck's constant (J·s)
ccc = 2.997925e10; % Speed of light (cm/s)
kkk = 1.380658e-23; % Boltzmann constant (J/K)
nnn = 6.022136e23; % Avogadro's number (1/mol)

% Evaluated Constants
hck = hhh * ccc / kkk;
hckt0 = hck / T0;
hckt = hck / Tref;
hcktt0 = hckt0 - hckt;

% Multiplier for pressure-based absorption coefficient
cr = nnn / (8.314e1 * Tref);
klmin = 1e-9;
% Multiplier for linear absorption coefficient
if ipl == 0
    %cr = cr * xmfr(ifg) * P;
    cr = cr * x * patm;            % patm or P?
    klmin = 1e-9 * x * patm;       % patm or P?
end

%% Setup appropriate gas parameters
% 1) Filename
% 2) Molar Mass of gas (g/mol)
% 3) Vibrational and rotational partition functions
switch ifg
    case 1 % Carbon Dioxide (CO2)
        disp('Start of absc loop for CO2');
        filename = getfilename(ifg,database);
        gasname = 'CO2';
        molemass = 44;
        V0 = (1 - exp(-666 * hckt0))^2 * (1 - exp(-2396 * hckt0)) * ...
            (1 - exp(-1351 * hckt0));
        V = (1 - exp(-666 * hckt))^2 * (1 - exp(-2396 * hckt)) * ...
            (1 - exp(-1351 * hckt));
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0;
    case 2 % Water Vapor (H2O) Gas
        disp('Start of absc loop for H2O');
        filename = getfilename(ifg,database);
        gasname = 'H2O';
        molemass = 18;
        V0 = (1 - exp(-3652 * hckt0)) * (1 - exp(-1595 * hckt0)) * ...
            (1 - exp(-3756 * hckt0));
        V = (1 - exp(-3652 * hckt)) * (1 - exp(-1595 * hckt)) * ...
            (1 - exp(-3756 * hckt));
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0^1.5;
    case 3 % Methane (CH4)
        disp('Start of absc loop for CH4');
        filename = getfilename(ifg,database);
        gasname = 'CH4';
        molemass = 16;
        V0 = (1 - exp(-1306 * hckt0))^3 * (1 - exp(-1526 * hckt0))^2 * ...
            (1 - exp(-2914 * hckt0)) * (1 - exp(-3020 * hckt0))^3;
        V = (1 - exp(-1306 * hckt))^3 * (1 - exp(-1526 * hckt))^2 * ...
            (1 - exp(-2914 * hckt)) * (1 - exp(-3020 * hckt))^3;
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0^1.5;
    case 4 % Ammonia (NH3)
        filename = getfilename(ifg,database);
        gasname = 'NH3';
        molemass = 17;
        V0 = (1 - exp(-3337 * hckt0)) * (1 - exp(-950 * hckt0)) * ...
            (1 - exp(-3448 * hckt0))^2 * (1 - exp(-1627 * hckt0))^2;
        V = (1 - exp(-3337 * hckt)) * (1 - exp(-950 * hckt)) * ...
            (1 - exp(-3448 * hckt))^2 * (1 - exp(-1627 * hckt))^2;
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0^1.5;
    case 5 % Carbon Monoxide (CO)
        filename = getfilename(ifg,database);
        gasname = 'CO';
        molemass = 28;
        V0 = 1 - exp(-2143 * hckt0);
        V = 1 - exp(-2143 * hckt);
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0;
    case 6 % Nitric Oxide (NO)
        filename = getfilename(ifg,database);
        gasname = 'NO';
        molemass = 30;
        V0 = 1 - exp(-1876 * hckt0);
        V = 1 - exp(-1876 * hckt);
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0;
    case 7 % Nitrous Oxide (N2O)
        filename = getfilename(ifg,database);
        gasname = 'N2O';
        molemass = 44;
        V0 = (1 - exp(-589 * hckt0))^2 * (1 - exp(-1285 * hckt0)) * ...
            (1 - exp(-2224 * hckt0));
        V = (1 - exp(-589 * hckt))^2 * (1 - exp(-1285 * hckt)) * ...
            (1 - exp(-2224 * hckt));
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0;
    case 8 % Nitrogen Dioxide (NO2)
        filename = getfilename(ifg,database);
        gasname = 'NO2';
        molemass = 46;
        V0 = (1 - exp(-750 * hckt0)) * (1 - exp(-1318 * hckt0)) * ...
            (1 - exp(-1618 * hckt0));
        V = (1 - exp(-750 * hckt)) * (1 - exp(-1318 * hckt)) * ...
            (1 - exp(-1618 * hckt));
        VV0 = V / V0;
        TT0 = T0 / Tref;
        RR0 = TT0^1.5;
    otherwise
        error('Gas type not included');
end
VR0 = VV0 * RR0;

%% Setup additional parameters for evaluating absorption coefficient
% Voigt Profile Inclusion
voigt_profile = false;
if nargin > 9
    voigt_profile = voigt_pfl;
end
disp(strcat('Voigt profile is set to ',string(voigt_profile)));
% Constants for evaluating voigt function
RTLN2 = 0.8325546; % sqrt(log(2))
RTPI = 1.772454;   % sqrt(pi)
% Voigt line parameter
mass = molemass * 1e-3 / nnn;
bd0 = 1e2 * sqrt(2 * kkk * Tref * log(2) / mass) / ccc;

% Calculate necessary wavenumbers and absorption coefficients
number = floor((wvnm_e - wvnm_b) / wvnmst) + 1;
wvnm = wvnm_b + (0:number-1)' * wvnmst;
absc = zeros(number,1);

% Planck-Mean Absorption Coefficient Calculation
kplancksum = 0.0;

%% Get line information from HITRAN/HITEMP par files
if exist('data','var') && exist('lines','var')
    disp("Data provided in function, skipping file read!");
else
    switch database
        case 44 % HITRAN
            savefile = strcat('hitran',gasname,'data.mat');
        case 55 % HITEMP
            savefile = strcat('hitemp',gasname,'data.mat');
    end
    if isfile(savefile)
        load(savefile,'data','lines');
        disp("Data loaded from saved mat file!");
        disp(['Gas ', num2str(ifg), ', lines read: ', num2str(lines)]);
    else
        [data, lines] = Getdata(filename, wvnm_b, wvnm_e);
        disp(['Gas ', num2str(ifg), ', lines read: ', num2str(lines)]);
        save(savefile,'data','lines','-v7.3');
        disp(['Data saved in file ',savefile]);
    end
end

%% Scan over lines
c1sigt4 = c1 / (sigma * Tref^4);
for l = 1:lines
%     if mod(l, 10000) == 0
%         disp(['Reading line #', num2str(l)]);
%     end

    line_width = (data(l, 4) * x + ...
        data(l, 3) * (1.0 - x)) * patm * TT0^data(l, 6);
    % molecule-based intensity
    intensity = data(l, 2) * VR0 * exp(hcktt0 * data(l, 5));
    % pressure-based or linear intensity
    intensity = intensity * cr * (1.0 - exp(-data(l, 1) * hckt))...
        / (1.0 - exp(-data(l, 1) * hckt0));

    % Planck-Mean absorption calculation (LBL)
    kplancksum = kplancksum + intensity * c1sigt4 * data(l, 1)^3 ...
        / (exp(hck / Tref * data(l, 1)) - 1.0);

    % absorption coefficient at line center
    klmax = intensity / (pi * line_width);
    %wing = 700*line_width;
    %wing_wd = floor(wing/wvnmst)+1;
    if klmax < klmin
        continue;
    end

    % Voigt Parameters
    % Doppler Half-Width
    bd = data(l,1)*bd0;
    % Avoid division by zero
    bd = max(bd,1e-10);

    % BD2 is the Doppler halfwidth at 1/e height (cm^-1)
    BD2 = bd / RTLN2;

    % Complex argument for the Voigt profile Z
    imagZ = line_width/BD2;

    % Compute the spectral absorption coefficient
    preKETA = intensity / (RTPI * BD2);

    % Find wavenumber (subscript) closest to line center
    icl = floor((data(l, 1) - wvnm_b) / wvnmst) + 1;
    % If icl is outside the range set it to 1 or number for <1 and >number
    % respectively
    icl = max(1,min(icl,number));

    % Scan over adjacent wavenumbers to see whether the line contributes to absco
    % Forward contribution
    for i = icl:number
        detaNum = data(l, 1) - wvnm(i);
        deta = detaNum / line_width;
        if voigt_profile || (line_width/bd<10)
            %dk = voigt(intensity,line_width,bd,data(l,1)-wvnm(i));
            Z = complex(detaNum/BD2,imagZ);
            dk = preKETA * real(W4(Z));
        else
            dk = klmax / (1 + deta^2);
        end
       absc(i) = absc(i) + dk;
        if dk < klmin
            break;
        end
    end
    % Backward contribution
    for i = icl-1:-1:1
        detaNum = data(l, 1) - wvnm(i);
        deta = detaNum / line_width;
        if voigt_profile || (line_width/bd<10)
            %dk = voigt(intensity,line_width,bd,data(l,1)-wvnm(i));
            Z = complex(detaNum/BD2,imagZ);
            dk = preKETA * real(W4(Z));
        else
            dk = klmax / (1 + deta^2);
        end
        absc(i) = absc(i) + dk;
        if dk < klmin
            break;
        end
    end
end

kpLBL = 0;
for i=1:number
    kpLBL = kpLBL + absc(i)*c1sigt4*wvnmst*wvnm(i)^3/(exp(hck/Tref*wvnm(i))-1);
end

% Calculate percentage error
kperr = 100 * (1.0 - kpLBL / kplancksum);

% Display results
fprintf(' k_Pl-sum = %.4e,  k_Pl-lbl = %.4e; error = %.2f%%\n', kplancksum, kpLBL, kperr);

% Check if the error exceeds the threshold
if kperr > 0.5
    disp('Spectral resolution questionable: decrease wvnst!');
end
temp=0;
end