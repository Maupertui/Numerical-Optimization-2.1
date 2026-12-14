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

    %x_bar = 2 * ones(n, 1);

    [center_X, radius_X] = generate_domain(x_bar, n);

    f_idx = 1; %1 for f_A1, 2 for f_A2 untill we separate the mains

    if f_idx == 1
        f0 = f_A1(x_bar);
    else
        f0 = f_A2(x_bar);
    end

    % EXACT DERIVATIVES
    % For each dimension, look for a configuration of parameters (ρ, c1, tolerance,
    % number of steps, etc.) that guarantee the convergence to a minimum (if possible). It is not
    % necessary to find the “best” configuration.
    % Collect, analyze, and comment the results (see Section 3 for details).

    % APPROXIMATED GRADIENT
    % Use Finite Differences and do not change the values of (ρ, c1, tolerance, number of steps, etc.)
    % do NOT look for new one, better ones.

    % Store results per dimension
    x_bar_all{k} = x_bar;
    center_X_all{k} = center_X;
    radius_X_all(k) = radius_X;
    f0_all(k) = f0;
end

% IF xhat is not available because we were not able to find a nìminimiser of the function, we can geenrate xtilde.
% xtilte follows a normal distribution with x_bar as mean and (||x_bar - xhat||/3)*In as standard devaition.
