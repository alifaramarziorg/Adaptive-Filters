function [A,E] = nlms(x, d, alpha, nord, A_in)
    % Ensure x is in the required matrix form
    x = convmtx(x(:), nord+abs(length(d)-length(x))); % Create convolution matrix
    
    x = x(1:length(d), 1:nord); % Trim to match `d`

    [M, a] = size(x);
    N = nord;
    if nargin < 5
        A_in = zeros(1, N);
    end
    A_in = A_in(:).'; % Ensure it's a row vector

    E = zeros(M, 1); % Initialize error vector
    A = zeros(M, N); % Initialize filter coefficient matrix

    % Initial calculations
    E(1) = d(1) - A_in * x(1, :).';
    A(1, :) = A_in + alpha * E(1) * conj(x(1, :));
    epsilon = 1e-8;
    % Iterate through time steps
    for k = 2:M
        E(k) = d(k) - A(k - 1, :) * x(k, :).';
        norm_x = norm(x(k, :))^2;
        A(k, :) = A(k - 1, :) + alpha/(epsilon+norm_x) * E(k) * conj(x(k, :));
    end
end
