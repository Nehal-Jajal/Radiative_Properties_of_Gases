function kpLBL = getPlanckMeanAbs(absc, wvnm, wvnmst, Tref)% Radiation Constants
    c1 = 3.7419e-12; % First radiation constant (W·cm^2)
    sigma = 5.67e-12; % Stefan-Boltzmann constant (W·cm^-2·K^-4)
    hhh = 6.626076e-34; % Planck's constant (J·s)
    ccc = 2.997925e10; % Speed of light (cm/s)
    kkk = 1.380658e-23; % Boltzmann constant (J/K)
    % Evaluated Constants
    hck = hhh * ccc / kkk;
    c1sigt4 = c1 / (sigma * Tref^4);

    kpLBL = 0;
    for i=1:length(absc)
        kpLBL = kpLBL + absc(i)*c1sigt4*wvnmst*wvnm(i)^3/(exp(hck/Tref*wvnm(i))-1);
    end
end
