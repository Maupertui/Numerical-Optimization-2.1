function g = grad_A1(x)
    x = x(:);
    n = numel(x);

    % Residuals r_i = x_i - x_{i+1}^2/10 and s = x_n - x_1^2/10
    r = x(1:end-1) - (x(2:end).^2) / 10;
    s = x(end) - (x(1)^2) / 10;

    g = zeros(n, 1);
    g(1:n-1) = g(1:n-1) + r;                  % d r_i / d x_i = 1
    g(2:n) = g(2:n) - (x(2:n) / 5) .* r;      % d r_i / d x_{i+1} = -x_{i+1}/5
    g(n) = g(n) + s;                          % d s / d x_n = 1
    g(1) = g(1) - (x(1) / 5) * s;             % d s / d x_1 = -x_1/5
end
