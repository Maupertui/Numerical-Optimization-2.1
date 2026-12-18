function [center, radius] = generate_domain(x_bar, n)
    %ensure x_bar is a column vector
    x_bar = x_bar(:);

    % eps_vec ~ U([-sqrt(n)/2, sqrt(n)/2]^n)
    half_len = sqrt(n) / 2;
    eps_vec = -half_len + 2 * half_len * rand(n, 1);
    
    % eps_scalar ~ N(0, sqrt(n))
    eps_scalar = sqrt(n) * randn(1,1);
    
    % Ball X = B(x_bar + eps_vec, |eps_scalar|)
    center = x_bar + eps_vec;

    %added a 0.1 tollerance to ensure that the genrated domain never has radius 0
    radius = max(abs(eps_scalar), 0.1);
end