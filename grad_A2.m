function g = grad_A2(x)
    p = 8;

    x = x(:);
    n = numel(x);
    k = (1:n)';

    gamma = 1 + 0.5 * (p ./ (9 + k.^2)) .* (1 + 0.2 * (-1).^(p + k));

    % x_k appears in term k (via cos), in term k+1 (+gamma_k sin x_k)
    % and in term k-1 (-gamma_k sin x_k)
    coef = (k + 1) .* (k < n) - (k - 1) .* (k > 1);

    g = k .* sin(x) + coef .* gamma .* cos(x);
end
