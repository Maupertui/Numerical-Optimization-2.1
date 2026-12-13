clear; clc;

student_id = 323016;
rng(student_id);

dims = [2, 1e3, 1e5];
h_vals = [1e-12, 1e-8, 1e-4];

%pre-allocate the storage before the for loop so we can save the results
%for every dimension instead of overwriting them for each interaction
num_dims = numel(dims);
x_bar_all = cell(num_dims, 1);
center_X_all = cell(num_dims, 1);
radius_X_all = zeros(num_dims, 1);
f0_all = zeros(num_dims, 1);

for k = 1:num_dims
    n = dims(k);
    x_bar = 2 * ones(n, 1);

    % 1. eps_vec ~ U([-sqrt(n)/2, sqrt(n)/2]^n)
    half_len = sqrt(n) / 2;
    eps_vec = -half_len + 2 * half_len * rand(n, 1);

    % 2. eps_scalar ~ N(0, sqrt(n))
    eps_scalar = sqrt(n) * randn(1, 1);

    % Ball X = B(x_bar + eps_vec, |eps_scalar|)
    center_X = x_bar + eps_vec;
    radius_X = abs(eps_scalar);

    % Evaluate function at starting point
    if f_idx == 1
        f0 = prob76(x_bar);
    else
        f0 = prob16(x_bar, 8);
    end

    % Store results per dimension
    x_bar_all{k} = x_bar;
    center_X_all{k} = center_X;
    radius_X_all(k) = radius_X;
    f0_all(k) = f0;
end

%A.1 Problem 76
function f = prob76(x)
    x = x(:); % Ensure column vector
    n = numel(x);
    if n < 2
        error('Input vector x must have at least 2 elements.');
    end
    
    % First half of the sum
    f_y = x(1:end-1) - (x(2:end).^2) / 10;
    
    % Second part of the sum
    s_y = x(end) - (x(1)^2) / 10;
    
    % Combine all squared residuals
    y = [f_y; s_y];
    f = 0.5 * sum(y.^2);
end

%A.2 Tailored parameterization of Problem 16
function f = prob16(x, p)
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