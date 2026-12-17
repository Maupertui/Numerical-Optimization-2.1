function [xk, fk, gradfk_norm, k, xseq, btseq, stat_norm] = ...
    PGM_feasible_direction(x0, gamma, Pi_X, f, gradf, alpha0, ...
    kmax, tolstat, c1, rho, btmax, tolx)

% f(xk + alpha * pik) <= fk + alpha * c1 * grad(f(xk))' * pik
farmijo = @(fk, alpha, c1_gradfk_pik) ...
    fk + alpha * c1_gradfk_pik;

% Initializations
n = length(x0);
if n == 2
    xseq = zeros(n, kmax);
else
    xseq = [];
end
btseq = zeros(1, kmax);

% Initial projection on X
xk = Pi_X(x0);
x0 = xk;

fk = f(xk);
k = 0;

gradfk = gradf(xk);
gradfk_norm = norm(gradfk);
deltaxk = tolx + 1;
% stationarity point 
stat_norm=stationarity(xk, gradfk, Pi_X);

while k < kmax && stat_norm > tolstat && deltaxk >= tolx
    % Compute the descent direction not projected
    pk = -gradfk;

    % intermediate point, projection on X and feasible direction
    xhatk = xk + gamma * pk;
    xtildek = Pi_X(xhatk);
    pik = xtildek - xk;

    % Reset the value of alpha
    alpha = alpha0;

    % Compute the candidate new xk
    xnew = xk + alpha * pik;
    
    % Compute the value of f in the candidate new xk
    fnew = f(xnew);

    c1_gradfk_pik = c1 * (gradfk' * pik);
    bt = 0;


    % Backtracking 
    while bt < btmax && fnew > farmijo(fk, alpha, c1_gradfk_pik)
        % reduce the value of alpha
        alpha = rho * alpha;

        % Update xnew and fnew w.r.t the reduced alpha
        xnew = xk + alpha * pik;
        fnew = f(xnew);

        % Increase the counter by one
        bt = bt + 1;
    end

    if bt == btmax && fnew > farmijo(fk, alpha, c1_gradfk_pik)
        warning(['ATTENTION: armijo NOT satisfied after all BT steps (iteration ', ...
            num2str(k), ') !'])
        break
    end

    % Variation between the old and the new xk
    deltaxk = norm(xnew - xk);

    % Update xk, fk, gradfk, gradfk_norm
    xk = xnew;
    fk = fnew;
    gradfk = gradf(xk);
    gradfk_norm = norm(gradfk);
    stat_norm=stationarity(xk, gradfk, Pi_X);

    % Increase the step by one
    k = k + 1;

    % Store current xk only for n = 2
    if n == 2
        xseq(:, k) = xk;
    end

    % Store bt iterations in btseq
    btseq(k) = bt;
end
% Cut xseq to the correct size
% and add the initial point x0
if n == 2
    xseq = xseq(:, 1:k);
    xseq = [x0, xseq];
end

% Cut btseq to the correct size
btseq = btseq(1:k);
end