function result = W4(Z) %#codegen
    % Computes the complex probability function W(Z) = exp(-Z^2) * erfc(-i*Z)
    % in the upper half-plane Z = X + i*Y (i.e., for Y >= 0).
    % Maximum relative error of both real and imaginary parts is < 1e-4.
    %
    % Input:
    %   Z - Complex input value
    % Output:
    %   W4 - Complex probability function value

    % Extract real and imaginary parts of Z
    X = real(Z);
    Y = imag(Z);

    % Compute T and S
    T = complex(Y, -X);
    S = abs(X) + Y;

    % Define constants
    C1 = 0.5641896; % 1 / sqrt(pi)

    % Region I: S >= 15
    if S >= 15
        result = T * C1 ./ (0.5 + T .* T);

    % Region II: 5.5 <= S < 15
    elseif S >= 5.5
        U = T .* T;
        result = T .* (1.410474 + U .* C1) ./ (0.75 + U .* (3 + U));

    % Region III: Y >= 0.195 * abs(X) - 0.176
    elseif Y >= 0.195 * abs(X) - 0.176
        result = (16.4955 + T .* (20.20933 + T .* (11.96482 + T .* (3.778987 + T .* 0.5642236)))) ./ ...
             (16.4955 + T .* (38.82363 + T .* (39.27121 + T .* (21.69274 + T .* (6.699398 + T)))));

    % Region IV: Else
    else
        U = T .* T;
        result = exp(U) - T .* (36183.31 - U .* (3321.9905 - U .* (1540.787 - U .* (219.0313 - ...
             U .* (35.76683 - U .* (1.320522 - U .* 0.56419)))))) ./ ...
             (32066.6 - U .* (24322.84 - U .* (9022.228 - U .* (2186.181 - U .* (364.2191 - ...
             U .* (61.57037 - U .* (1.841439 - U)))))));
    end
end