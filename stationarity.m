function stat_norm = stationarity(x, gradfx, Pi_X)

    stat_norm = norm(x-Pi_X*(x-gradfx));

end 