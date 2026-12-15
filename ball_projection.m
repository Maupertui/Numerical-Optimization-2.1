function [yhat] = ball_projection(y, center, radius)
    %ensures that y and c are column vectors
    y = y(:);
    c = center(:);

    %check the distance and compute the Euclidean distance
    diff = y(:) - c;
    dist = norm(diff, 2);

    %check if the final position is inside or outside
    if dist <= radius || dist == 0
        p = y(:);
    else
        p = c + (radius / dist) * diff;
    end

    yhat = reshape(p, size(y));
end