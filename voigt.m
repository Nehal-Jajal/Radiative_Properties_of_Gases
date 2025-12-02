function KETA = voigt(S, BL, BD, DETA)
    % Computes the absorption coefficient for a Voigt line using the method
    % by J. Humlicek, J. Quant. Spectr. Rad. Transfer, v.27, pp.437-444, 1982.
    %
    % Inputs:
    %   S     - Line intensity (cm^-2)
    %   BL    - Lorentz halfwidth at half-height (cm^-1)
    %   BD    - Doppler halfwidth at half-height (cm^-1)
    %   DETA  - Wavenumbers away from line center (cm^-1)
    %
    % Output:
    %   KETA  - Spectral absorption coefficient at a wavenumber DETA removed
    %           from line center (cm^-1)

    % Constants
    RTLN2 = 0.8325546; % sqrt(log(2))
    RTPI = 1.772454;   % sqrt(pi)

    % Avoid division by zero
    if BD < 1.0e-10
        BD = 1.0e-10;
    end

    % BD2 is the Doppler halfwidth at 1/e height (cm^-1)
    BD2 = BD / RTLN2;

    % Complex argument for the Voigt profile
    Z = complex(DETA / BD2, BL / BD2);

    % Compute the spectral absorption coefficient
    KETA = S / (RTPI * BD2) * real(W4_fort(Z));
end