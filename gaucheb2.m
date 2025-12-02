function [x, w] = gaucheb2(n)
    % Gaussian quadrature for Chebyshev polynomials of the second kind
    % Inputs:
    %   n - Number of points
    % Outputs:
    %   x - Quadrature points
    %   w - Quadrature weights

    % Initialize arrays
    x = zeros(n, 1);
    w = zeros(n, 1);
    
    for k = 1:ceil((n + 1) / 2)
        theta = k * pi / (n + 1);
        x(k) = cos(theta);

        % Compute weights
        sum = 0;
        for m = 1:ceil((n + 1) / 2)
            sum = sum + sin((2 * m - 1) * theta) / (2 * m - 1);
        end
        w(k) = 4 * sin(theta) * sum / (n + 1);

        % Symmetry
        x(n + 1 - k) = -x(k);
        w(n + 1 - k) = w(k);
    end
end