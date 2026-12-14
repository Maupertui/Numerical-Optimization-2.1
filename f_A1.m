function f = f_A1(x)
    x = x(:); % Ensure column vector
    n = numel(x);
    if n < 2
        error('Input vector x must have at least 2 elements.');
    end
    
    % First half of the sum
    f_y = x(1:end-1) - (x(2:end).^2) / 10;
    
    % Second part of the sum
    s_y = x(end) - (x(1)^2) / 10;
    
    % Combine all squared residuals
    y = [f_y; s_y];
    f = 0.5 * sum(y.^2);
end