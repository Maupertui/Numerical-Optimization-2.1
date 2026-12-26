function [xk, fk, gradfk_norm, k, xseq, btseq, stat_norm] = ...
    projgrad_arc(x0, gamma, Pi_X, f, gradf, ...
    kmax, tolstat, c1, rho, btmax, tolx)
% Inputs:
%   x0      - initial x (column vector n x 1)
%   gamma   - scalar step-scaling parameter or vector of length >= kmax
%   Pi_X    - function handle variable that characterizes Pi_X(X)
%   f       - objective function handle
%   gradf   - gradient function handle
%   kmax    - maximum outer iterations
%   tolstat - tolerance on stationarity
%   c1      - Armijo sufficient decrease parameter in (0, 1)
%   rho     - backtracking contraction factor in (0, 1)
%   btmax   - maximum backtracking steps per iteration
%   tolx    - tolerance on iterate change


% Armijo condition along the projection arc with alpha = 1
farmijo = @(fk, c1_gradfk_step) fk + c1_gradfk_step;

% Initializations
n = length(x0);
xk = Pi_X(x0);
if n == 2

    xseq = zeros(n,kmax+1);
    xseq(:,1) = xk;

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
stat_norm = norm(xk - Pi_X(xk - gradfk));
deltaxk = tolx + 1;

while k < kmax && stat_norm >= tolstat && deltaxk >= tolx
    % Descent direction
    pk = -gradfk;

    % Start backtracking from the trial arc parameter gamma_k
    gamma_k = gamma;

    % Candidate point along the projection arc
    xhatk = xk + gamma_k * pk;
    xnew = Pi_X(xhatk);
    fnew = f(xnew);

    % Displacement along the arc: xnew - xk
    stepk = xnew - xk;
    c1_gradfk_step = c1 * (gradfk' * stepk);
    bt = 0;

    % Backtracking along the projection arc by shrinking gamma_k
    while bt < btmax && fnew > farmijo(fk, c1_gradfk_step)
        % Reduce the arc parameter gamma_k
        gamma_k = rho * gamma_k;

        % Recompute projected point along the arc and function value
        xhatk = xk + gamma_k * pk;
        xnew = Pi_X(xhatk);
        fnew = f(xnew);

        % Update displacement and Armijo RHS for the new xnew
        stepk = xnew - xk;
        c1_gradfk_step = c1 * (gradfk' * stepk);

        % Increase backtracking counter
        bt = bt + 1;
    end

    if bt == btmax && fnew > farmijo(fk, c1_gradfk_step)
        warning(['ATTENTION: armijo NOT satisfied after all BT steps (iteration ', ...
            num2str(k), ') !'])
        break
    end

    % Variation between old and new xk
    deltaxk = norm(stepk);

    % Update xk, fk, gradfk, stat_norm
    xk = xnew;
    fk = fnew;
    gradfk = gradf(xk);
    
    stat_norm = norm(xk - Pi_X(xk - gradfk));

    % Increase iteration counter
    k = k + 1;

    % Store iterates and backtracking counts
    if n == 2
        xseq(:,k+1) = xk;
    end
    btseq(k) = bt;
end

gradfk_norm = norm(gradfk);
if n == 2
    xseq = xseq(:,1:k+1);
end
btseq = btseq(1:k);


end