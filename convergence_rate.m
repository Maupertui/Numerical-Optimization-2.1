function [rate_str, rate_val] = convergence_rate(xseq, x_star)
% CONVERGENCE_RATE - Estimates empirical convergence rate of optimization sequence
%
% Syntax:
%   [rate_str, rate_val] = convergence_rate(xseq)
%   [rate_str, rate_val] = convergence_rate(xseq, x_star)
%
% Inputs:
%   xseq   - Iterate history matrix [n x (k+1)] or vector of stationarity/error norms
%   x_star - (Optional) Known minimizer vector [n x 1]. Defaults to xseq(:, end).
%
% Outputs:
%   rate_str - Character vector description ("Linear", "Superlinear", "Sublinear", "N/A")
%   rate_val - Estimated asymptotic reduction factor C = ||x_{k+1}-x*|| / ||x_k-x*||

if isempty(xseq) || size(xseq, 2) < 3
    rate_str = 'N/A';
    rate_val = NaN;
    return;
end

if isvector(xseq) && size(xseq, 1) == 1
    % Passed as 1D norm sequence
    err = xseq(:)';
else
    % Passed as coordinate matrix [n x (k+1)]
    if nargin < 2 || isempty(x_star)
        x_star = xseq(:, end);
    end
    err = sqrt(sum((xseq - x_star(:)).^2, 1));
end

% Remove tiny numerical residual errors
valid_idx = find(err > 1e-14);
if length(valid_idx) < 3
    rate_str = 'Linear';
    rate_val = 0.5;
    return;
end
err = err(valid_idx);

% Calculate consecutive error contraction ratios e_{k+1} / e_k
ratios = err(2:end) ./ err(1:end-1);
ratios = ratios(isfinite(ratios) & ratios > 0);

if isempty(ratios)
    rate_str = 'Linear';
    rate_val = 0.5;
    return;
end

% Take median ratio over the second half of iterations to ignore initial transient steps
mid_start = max(1, floor(length(ratios)/2));
rate_val = median(ratios(mid_start:end));

if rate_val > 0.001 && rate_val < 0.999
    rate_str = 'Linear';
elseif rate_val <= 0.001
    rate_str = 'Superlinear';
else
    rate_str = 'Sublinear';
end
end
