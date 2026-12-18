function [yhat] = ball_projection(y, center, radius)
% Inputs:
%   y      - Point to project (vector of length n)
%   center - Center of the ball B(c, r)
%   radius - Positive radius of the ball
%
% Output:
%   yhat   - Projected point, retaining the original shape of y

    orig_size = size(y);
    %ensures that y and c are column vectors
    y = y(:);
    c = center(:);

    %check the distance and compute the Euclidean distance
    diff = y(:) - c;
    dist = norm(diff, 2);

    %check if the final position is inside or outside
    if dist <= radius || dist == 0
        p = y;
    else
        p = c + (radius / dist) * diff;
    end

    yhat = reshape(p, orig_size);
end