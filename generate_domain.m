function [x_bar, center, radius] = generate_domain(n)
    x_bar = 2 * ones(n, 1);
    
    % eps_vec ~ U([-sqrt(n)/2, sqrt(n)/2]^n)
    half_len = sqrt(n) / 2;
    eps_vec = -half_len + 2 * half_len * rand(n, 1);
    
    % eps_scalar ~ N(0, sqrt(n))
    eps_scalar = sqrt(n) * randn(1, 1);
    
    % Ball X = B(x_bar + eps_vec, |eps_scalar|)
    center = x_bar + eps_vec;
    radius = abs(eps_scalar);
end