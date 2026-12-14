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

    [x_bar, center_X, radius_X] = generate_domain(n);

    f_idx = 1; %1 for f_A1, 2 for f_A2 untill we separate the mains

    if f_idx == 1
        f0 = f_A1(x_bar);
    else
        f0 = f_A2(x_bar);
    end

    % Store results per dimension
    x_bar_all{k} = x_bar;
    center_X_all{k} = center_X;
    radius_X_all(k) = radius_X;
    f0_all(k) = f0;
end
