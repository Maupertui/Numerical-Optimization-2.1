%% MAIN_TEST - Compare both projected gradient methods and gradient choices
% Development test: use n = 2 until projgrad_arc handles large n efficiently.
% Required files in MATLAB path: PGM_feasible_direction, projgrad_arc,
% f_A1, f_A2, ball_projection, generate_domain, stationarity.
% Optional (skipped if missing): grad_A1, grad_A2,
% grad_c_fd_A1, grad_c_fd_A2.

clear; clc; close all;
rng(323016);

%% SETTINGS
n = 2;
f_idx = 1;                 % 1 -> A.1, 2 -> A.2
h_vals = [1e-12, 1e-8, 1e-4];

gamma_FD = 1;
gamma_arc = 1;
alpha0 = 1;

kmax = 1000;
tolstat = 1e-6;
tolx = 1e-12;

c1 = 1e-4;
rho = 0.5;
btmax = 50;

assert(n == 2, ...
    'Use n=2 until projgrad_arc storage is optimized.');

assert(gamma_FD > 0 && gamma_arc > 0 && ...
       alpha0 > 0 && alpha0 <= 1, ...
       'Invalid gamma or alpha0.');

assert(c1 > 0 && c1 < 1 && ...
       rho > 0 && rho < 1, ...
       'Invalid Armijo parameters.');

%% SELECT PROBLEM
if f_idx == 1

    f = @f_A1;
    exact_name = 'grad_A1';
    cfd_name = 'grad_c_fd_A1';

    x_bar = 2 * ones(n,1);

elseif f_idx == 2

    f = @f_A2;
    exact_name = 'grad_A2';
    cfd_name = 'grad_c_fd_A2';

    x_bar = ones(n,1);

else
    error('f_idx must be 1 or 2.');
end

%% GENERATE DOMAIN
[center_X, radius_X] = generate_domain(x_bar, n);

assert(isscalar(radius_X) && ...
       isfinite(radius_X) && radius_X > 0, ...
       'Invalid radius from generate_domain.');

assert(numel(center_X) == n && ...
       all(isfinite(center_X)), ...
       'Invalid center from generate_domain.');

Pi_X = @(y) ball_projection(y, center_X, radius_X);

x0 = Pi_X(x_bar);
f0 = f(x0);

%% DETECT AVAILABLE GRADIENTS
has_exact = exist(exact_name, 'file') == 2;
has_cfd = exist(cfd_name, 'file') == 2;

if ~has_exact
    warning('%s.m is missing: exact runs skipped.', exact_name);
end

if ~has_cfd
    warning('%s.m is missing: CFD runs skipped.', cfd_name);
end

assert(has_exact || has_cfd, ...
    'No gradient available for this problem.');

if has_exact
    exact_grad = str2func(exact_name);
end

if has_cfd
    cfd_grad = str2func(cfd_name);
end

fprintf('\nPROBLEM A.%d | n = %d\n', f_idx, n);
fprintf('Radius = %.8e\n', radius_X);
fprintf('Initial f = %.8e\n', f0);

%% GRADIENT CHECK
if has_exact && has_cfd

    g_ref = exact_grad(x0);
    fd_error = zeros(numel(h_vals),1);

    for j = 1:numel(h_vals)

        g_fd = cfd_grad(x0, h_vals(j));

        fd_error(j) = norm(g_fd - g_ref) / ...
                      max(1, norm(g_ref));
    end

    gradient_check = table(h_vals(:), fd_error, ...
        'VariableNames', {'h', 'RelativeError'});

    fprintf('\nCFD GRADIENT ERRORS AT x0:\n');
    disp(gradient_check);

end

%% INITIALIZE COMPARISON TABLE
variable_names = { ...
    'Method','Gradient','h','Gamma', ...
    'InitialF','FinalF', ...
    'StatUsed','StatExact', ...
    'Iterations','Backtracking','TimeSec', ...
    'Feasible','StoppedOnStat'};

variable_types = { ...
    'string','string','double','double', ...
    'double','double', ...
    'double','double', ...
    'double','double','double', ...
    'logical','logical'};

T = table('Size', [0,numel(variable_names)], ...
    'VariableTypes', variable_types, ...
    'VariableNames', variable_names);

methods = {'Feasible Direction', 'Projection Arc'};
runs = {};  

%% RUN BOTH METHODS
for m = 1:2

    for j = 0:numel(h_vals)

        % Select exact or approximated gradient
        if j == 0

            if ~has_exact
                continue;
            end

            gradf = exact_grad;
            grad_label = 'Exact';
            h = NaN;

        else

            if ~has_cfd
                continue;
            end

            h = h_vals(j);
            gradf = @(x) cfd_grad(x,h);

            grad_label = sprintf('CFD h=%g',h);

        end

        % Select gamma
        if m == 1
            gamma = gamma_FD;
        else
            gamma = gamma_arc;
        end

        % Execute PGM
        tic;

        if m == 1

            [xk,fk,~,k,xseq,btseq,stat_used] = ...
                PGM_feasible_direction( ...
                x0,gamma,Pi_X,f,gradf,alpha0, ...
                kmax,tolstat,c1,rho,btmax,tolx);

        else

            [xk,fk,~,k,xseq,btseq,stat_used] = ...
                projgrad_arc( ...
                x0,gamma,Pi_X,f,gradf, ...
                kmax,tolstat,c1,rho,btmax,tolx);

        end

        elapsed = toc;

        %% EVALUATE RESULT
        stat_exact = NaN;

        if has_exact
            stat_exact = stationarity( ...
                xk, exact_grad(xk), Pi_X);
        end

        feasible = all(isfinite(xk)) && ...
            norm(xk-center_X) <= ...
            radius_X + 1e-10*max(1,radius_X);

        stopped_on_stat = isfinite(stat_used) && ...
                          stat_used <= tolstat;

        %% STORE RESULT
        T(end+1,:) = { ...
            string(methods{m}), ...
            string(grad_label), ...
            h, gamma, f0, fk, ...
            stat_used, stat_exact, ...
            k, sum(btseq), elapsed, ...
            feasible, stopped_on_stat};

        %% STORE HISTORY FOR n=2
        assert(size(xseq,1) == 2 && ...
               size(xseq,2) == k+1, ...
               'Unexpected trajectory size.');

        fseq = zeros(1,k+1);
        statseq = zeros(1,k+1);

        for it = 1:k+1

            xi = xseq(:,it);

            fseq(it) = f(xi);

            statseq(it) = stationarity( ...
                xi, gradf(xi), Pi_X);

        end

        run.label = sprintf('%s | %s', ...
            methods{m}, grad_label);

        run.xseq = xseq;
        run.fseq = fseq;
        run.statseq = statseq;

        runs{end+1} = run;

    end
end

%% DISPLAY COMPARISON
fprintf('\nCOMPARISON RESULTS:\n');
disp(T);

if any(~T.StoppedOnStat)
    warning('Some runs did not reach tolstat.');
end

if any(~T.Feasible)
    warning('Some final points are not feasible.');
end

%% FIGURE 1: TRAJECTORIES
margin = max(1e-5,1.3*radius_X);

a = linspace(center_X(1)-margin, ...
             center_X(1)+margin,120);

b = linspace(center_X(2)-margin, ...
             center_X(2)+margin,120);

[A,B] = meshgrid(a,b);
Z = arrayfun(@(u,v) f([u;v]),A,B);

figure('Name','Trajectories');

contour(A,B,Z,25,'HandleVisibility','off');
hold on;

theta = linspace(0,2*pi,300);

plot(center_X(1)+radius_X*cos(theta), ...
     center_X(2)+radius_X*sin(theta), ...
     'k-', 'LineWidth',1.5, ...
     'HandleVisibility','off');

plot(x0(1),x0(2),'ko', ...
     'MarkerFaceColor','k', ...
     'HandleVisibility','off');

for j = 1:numel(runs)

    r = runs{j};

    plot(r.xseq(1,:),r.xseq(2,:),'-o', ...
         'DisplayName',r.label);

end

axis equal;
grid on;

xlabel('x_1');
ylabel('x_2');
title('Projected gradient trajectories');

legend('Location','bestoutside');
hold off;

%% FIGURE 2: CONVERGENCE
figure('Name','Convergence');

subplot(2,1,1);
hold on;

for j = 1:numel(runs)

    r = runs{j};

    plot(0:numel(r.fseq)-1,r.fseq, ...
         'DisplayName',r.label);

end

xlabel('Iteration');
ylabel('f(x_k)');
title('Objective value');
grid on;

legend('Location','bestoutside');

subplot(2,1,2);
hold on;

for j = 1:numel(runs)

    r = runs{j};

    semilogy(0:numel(r.statseq)-1, ...
             max(r.statseq,realmin), ...
             'DisplayName',r.label);

end

yline(tolstat,'k--','Tolerance', ...
      'HandleVisibility','off');

xlabel('Iteration');
ylabel('Stationarity (run gradient)');
title('Projected stationarity');
grid on;

%% FIGURE 3: PERFORMANCE
labels = cell(numel(runs),1);

for j = 1:numel(runs)
    labels{j} = runs{j}.label;
end

figure('Name','Performance');

subplot(2,1,1);

bar(T.Iterations);
ylabel('Iterations');
grid on;

xticks(1:height(T));
xticklabels(labels);
xtickangle(35);

subplot(2,1,2);

bar(T.Backtracking);
ylabel('Backtracking steps');
grid on;

xticks(1:height(T));
xticklabels(labels);
xtickangle(35);