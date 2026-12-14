function f = f_A2(x)
    p = 8;
    
    x = x(:);
    n = numel(x);
    idx = (1:n)';
    
    % gamma_i(p) for i = 1..n, with boundary conventions gamma_0 = gamma_{n+1} = 1
    gamma_mid = 1 + 0.5 * (p ./ (9 + idx.^2)) .* (1 + 0.2 * (-1).^(p + idx));
    gamma_ext = [1; gamma_mid; 1]; % indexed at 0..n+1 via (i+1)
    
    % Extended x with boundary conventions x_0 = x_{n+1} = 0
    x_ext = [0; x; 0];
    
    % Vectorized sum for i = 1...n
    term = (1 - cos(x)) ...
        + gamma_ext(1:n)   .* sin(x_ext(1:n)) ...
        - gamma_ext(3:n+2) .* sin(x_ext(3:n+2));
    
    f = sum(idx .* term);
end