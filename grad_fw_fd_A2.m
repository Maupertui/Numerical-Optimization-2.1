function g = grad_fw_fd_A2(x, h)
p = 8;

x = x(:);
n = numel(x);
k = (1:n)';

gamma = 1 + 0.5 * (p ./ (9 + k.^2)) .* (1 + 0.2 * (-1).^(p + k));
coef = (k + 1) .* (k < n) - (k - 1) .* (k > 1);

% Only part of f that depends on x_k (diagonal structure)
F = @(t) k .* (1 - cos(t)) + coef .* gamma .* sin(t);


% FW_FD
g = (F(x + h) - F(x)) / h;
end
