function [k,gg,af,kplanckfsk]=kdist(absc,wvnm,wvnmst,number,Tref,Tmin,Tmax,numT,ipl,kplancklbl)
% Standard temperature (K)
T0 = 296.0; 

% Necessary constants
hhh = 6.626076e-34; % Planck's constant (J·s)
ccc = 2.997925e10; % Speed of light (cm/s)
kkk = 1.380658e-23; % Boltzmann constant (J/K)
nnn = 6.022136e23; % Avogadro's number (1/mol)
hck = hhh * ccc / kkk;
hckt0 = hck / T0;

%% Calculate k-Distribution
% Calculate K-Distribution
% pwrK_MAX and pwrK_MIN define the maximum and minimum pwr(K) values.
% pwrK_STEP is the pwr(K) interval used to scan the spectrum.
% pwrK(i): pwr(K) values
% FF(i): F*DELTAK
% GG(i): G function (cumulative K-distribution function)
n_pwrk = 5000;
pwr = 0.1;
kdmin = 1e-7;
kdmax = -20.0;

% Find maximum kappa value
% Initialize Variables
% kmax = 1e-10;
% imax = 0;
% for i = 1:number
%     if absc(i) > kmax
%         kmax = absc(i);
%         imax = i;
%     end
% end
[kmax,imax]=max(absc);

% Output maximum kappa value
if ipl == 0
    fprintf('kmax = %.5f cm-1 at %.4f cm-1\n', kmax, wvnm(imax));
else
    fprintf('kmax = %.5f bar-1cm-1 at %.4f cm-1\n', kmax, wvnm(imax));
end

% Check if kmax exceeds kdmax
if kmax > kdmax && kdmax > 0.0
    disp('WARNING!!! kdmax is less than the maximum absorption coefficient!!');
end

% Define kmin and kmax for the K-distribution
kmin = max(1.0e-9, kdmin);
kmax = max(kdmax, kmax);

% Calculate pwrk_min, pwrk_max, and pwrk_step
pwrk_min = kmin^pwr;
pwrk_max = kmax^pwr;
pwrk_step = (pwrk_max - pwrk_min) / (n_pwrk - 1);

%% k-Distribution Loop
% Start of K-Distribution Loop
disp('Start of k-dist loop');

% Initialize pwrk and k arrays
% pwrk = zeros(1, n_pwrk + 1);
% k = zeros(1, n_pwrk + 1);
% for i = 0:n_pwrk
%     pwrk(i + 1) = (i - 1) * pwrk_step + pwrk_min;
%     k(i + 1) = pwrk(i + 1)^(1.0 / pwr);
% end
pwrk = pwrk_min + pwrk_step.*(-1:n_pwrk-1)';
k = pwrk.^(1/pwr);

% Initialize temperature-dependent constants
% c1sigt4 = zeros(1, numT + 1);
% T = zeros(1, numT + 1);
% c1sigt4(1) = c1 / (sigma * Tref^4) * wvnmst;
% T(1) = Tref;
% for it = 1:numT
%     T(it + 1) = max(300.0, Tmin + (Tmax - Tmin) * (it - 1) / (numT - 1));
%     c1sigt4(it + 1) = c1 / (sigma * T(it + 1)^4) * wvnmst;
% end
dT = (Tmax - Tmin)/(numT-1);
T = [Tref Tmin:dT:Tmax]';

% Radiation Constants
c1 = 3.7419e-12; % First radiation constant (W·cm^2)
c2 = 1.4388; % Second radiation constant (cm·K)
sigma = 5.67e-12; % Stefan-Boltzmann constant (W·cm^-2·K^-4)
c1sigt4 = c1 ./ (sigma*T.^4) * wvnmst;

% Extend absorption coefficient array
absc = [2 * absc(1) - absc(2); absc; 2 * absc(end) - absc(end - 1)];
kpwri = absc(1)^pwr;
ki = absc(1);
iaddo = max(1, floor((kpwri - pwrk_min) / pwrk_step + 1)) ...
    +1;

% Initialize ff array
ff = zeros((numT + 1),(n_pwrk + 2));

% Scan over spectrum
sum_eb = zeros((numT + 1),1);
for i = 1:number
    eb = c1sigt4 .* wvnm(i)^3 ./ (exp(hck ./ T .* wvnm(i)) - 1);
    sum_eb = sum_eb + eb;

    kpwrim1 = kpwri;
    kim1 = ki;
    kpwri = absc(i + 1)^pwr;    % (i+1) due to extension above
    ki = absc(i + 1);
    iadd = max(1, floor((kpwri - pwrk_min) / pwrk_step) + 1) ...
        +1;
    dtoto = 0.0;
    dk = ki - kim1;

    % New k-cell iadd > iaddo
    if iadd > iaddo
        for j = iaddo:iadd - 1
            %dtot = (k(j + 2) - kim1) / dk; % modified to account for index starting from 1
            dtot = (k(j + 1) - kim1) / dk;
            dlcl = dtot - dtoto;
            dtoto = dtot;
            %ff(:,j+1) = ff(:,j+1) + eb * dlcl;
            ff(:,j) = ff(:,j) + eb * dlcl;
        end
        %ff(:, iadd + 1) = ff(:, iadd + 1) + eb * (1 - dtot);
        ff(:, iadd) = ff(:, iadd) + eb * (1 - dtot);
    % New k-cell iadd < iaddo
    elseif iadd < iaddo
        for j = iaddo:-1:iadd + 1
            %dtot = (k(j + 1) - kim1) / dk; % modified to account for index
            dtot = (k(j) - kim1) / dk;
            dlcl = dtot - dtoto;
            dtoto = dtot;
            %ff(:,j+1) = ff(:,j+1) + eb * dlcl;
            ff(:,j) = ff(:,j) + eb * dlcl;
        end
        %ff(:, iadd + 1) = ff(:, iadd + 1) + eb * (1 - dtot);
        ff(:, iadd) = ff(:, iadd) + eb * (1 - dtot);
    % New k-cell iadd == iaddo
    else
        %ff(:, iadd + 1) = ff(:, iadd + 1) + eb;
        ff(:, iadd) = ff(:, iadd) + eb;
    end
    iaddo = iadd;
end
% Fix any machine precision small negative values to positive
ff = abs(ff);

% Flag empty k-bins (Updated to flag bin ID as per MATLAB indexing)
for i = 1:n_pwrk
    bin1st = i+1;
    if ff(1, i+1) > 0.0 % Possible index issue here
        break;
    end
end
for i = n_pwrk:-1:1
    binlst = i+1;
    if ff(1, i+1) > 0.0 % Possible index issue here
        break;
    end
end

% Correct k-values by half a bin upwards
for i = 1:(n_pwrk - 1)
    k(i+1) = 0.5 * (k(i+1) + k(i + 2));
end

% Calculate G functions
gg = zeros(numT + 1, n_pwrk + 2);
for it = 0:numT
    %(it + 1, binlst + 1) = 1.0;
    gg(it + 1, binlst) = 1.0;
    for i = binlst:-1:bin1st
        %gg(it + 1, i) = gg(it + 1, i + 1) - ff(it + 1, i + 1);
        gg(it + 1, i-1) = gg(it + 1, i) - ff(it + 1, i);
    end
    % Extrapolate to binlst+1
%     ff(it + 1, binlst + 2) = ff(it + 1, binlst) - 2 * ff(it + 1, binlst + 1);
%     gg(it + 1, binlst + 2) = 2.0 - gg(it + 1, binlst);
    ff(it + 1, binlst + 1) = ff(it + 1, binlst-1) - 2 * ff(it + 1, binlst);
    gg(it + 1, binlst + 1) = 2.0 - gg(it + 1, binlst-1);
    % Adjust G values if necessary
%     if gg(it + 1, bin1st) < 0.0
    if gg(it + 1, bin1st-1) < 0.0
        for i = binlst:-1:bin1st-1
            gg(it + 1, i) = (gg(it + 1, i) - gg(it + 1, bin1st-1)) / (1.0 - gg(it + 1, bin1st-1));
        end
    end
    % Set GG(i < bin1st) = 0
    gg(it + 1, 1:bin1st - 1) = 0.0; % Possible index issue here
    % Set GG(i > binlst) = 1
    gg(it + 1, (binlst+1):end) = 1.0000000000001; % Possible index issue here
end

% Calculate A-functions
numbins = binlst - bin1st + 1;
af = zeros(numT, n_pwrk);
for it = 1:numT
    for i = bin1st:binlst
%         af(it, i) = (ff(it + 1, i + 1) + 4 * ff(it + 1, i) + ff(it + 1, i - 1)) / ...
%                     (ff(1, i + 1) + 4 * ff(1, i) + ff(1, i - 1));
        af(it, i-1) = (ff(it + 1, i + 1) + 4 * ff(it + 1, i) + ff(it + 1, i - 1)) / ...
                    (ff(1, i + 1) + 4 * ff(1, i) + ff(1, i - 1));
    end
%     af(it, 1:(bin1st - 1)) = af(it, bin1st);
%     af(it, (binlst + 1):end) = af(it, binlst);
    af(it, 1:(bin1st - 2)) = af(it, bin1st-1);
    af(it, (binlst):end) = af(it, binlst-1);
end

% Smooth A-functions
as = af;
indexLoop = zeros(numbins,2);
for j = 1:25
    for it = 1:numT
        %for i = bin1st:binlst
        for i = bin1st-1:binlst-1
            im1 = floor(i-1+1/i); %max(1, i - 1);
            ip1 = ceil(i+1-i/n_pwrk); %min(n_pwrk, i + 1);
            indexLoop(i,:)=[im1 ip1];
            as(it, i) = (af(it, ip1) + 4 * af(it, i) + af(it, im1)) / 6.0;
            %as(it, i-1) = (af(it, ip1-1) + 4 * af(it, i-1) + af(it, im1-1)) / 6.0;
        end
    end
    af = as;
end

disp('End of k-dist loop');

% Calculate Planck Mean Absorption Coefficient
kplanckfsk = 0.0;
for i = bin1st:n_pwrk+1
    kplanckfsk = kplanckfsk + 0.5 * (k(i) + k(i - 1)) * (gg(1, i) - gg(1, i - 1));
end
% Verify with LBL Planck Mean Absorption Coefficient
kperr = 100 * (1.0 - kplanckfsk / kplancklbl);
% Display results
fprintf(' k_Pl-lbl = %.4e,  k_Pl-fsk = %.4e; error = %.2f%%\n', kplancklbl, kplanckfsk, kperr);
% Check if the error exceeds the threshold
if kperr > 0.5
    disp('k-distribution questionable: increase n_pwrk or change pwr!');
end

k = k(2:(n_pwrk+1));
gg = gg(:,2:(n_pwrk+1));

%% Compress Data
% Find first index where g value is 1
[nT,~] = size(gg);
lastIdx = zeros(length(nT),1);
for temp = 1:nT
    gIsOne = find(gg(temp,:)==1);
    lastIdx(temp)=gIsOne(1);
end
lastIdx = max(lastIdx);

% Compress to 501 from 5000 points by skipping 10 data points
k = k([1:10:end lastIdx]);
gg = gg(:,[1:10:end lastIdx]);

kplanckfsk = 0;
for i = 2:length(k)
    kplanckfsk = kplanckfsk + 0.5*(k(i)+k(i-1))*(gg(1,i)-gg(1,i-1));
end
gg = gg(2:end,:);
% Verify with LBL Planck Mean Absorption Coefficient
kperr = 100 * (1.0 - kplanckfsk / kplancklbl);
% Display results
fprintf('Compressed to 500 points - k_Pl-lbl = %.4e,  k_Pl-fsk = %.4e; error = %.2f%%\n', kplancklbl, kplanckfsk, kperr);
% Check if the error exceeds the threshold
if kperr > 0.5
    disp('k-distribution questionable: increase n_pwrk or change pwr!');
end

end