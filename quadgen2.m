function [g, w] = quadgen2(Cheb2, NoP, alpha)
    % Generate quadrature points and weights
    % Inputs:
    %   Cheb2 - Logical flag for Chebyshev quadrature
    %   NoP   - Number of points
    %   alpha - Optional transformation factor
    % Outputs:
    %   g - Quadrature points
    %   w - Quadrature weights

    % Local variables
    [gg, ww] = gaucheb2(2 * NoP);
    g = -gg(NoP + 1:2 * NoP);
    w = ww(NoP + 1:2 * NoP);

    if ~Cheb2 && nargin < 3
        % Transformation on Gauss-Chebyshev2 quadrature
        w = 1.5 * sqrt(1 - g) .* w;
        g = 1 - (1 - g).^1.5;
    elseif ~Cheb2 && nargin == 3
        % Transformation with alpha
        w = alpha * w .* (1 - g).^(alpha - 1);
        g = 1 - (1 - g).^alpha;
    end

    % Normalize weights
    w = w / sum(w);
end