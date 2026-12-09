function [wind,current] = projection_same(wind_u,wind_v,on_plat_u,on_plat_v)

    east_line_tilt_N = [55.4343 -4.55907];
    line_tilt_S = [55.5399 -4.80514];

    P1 = line_tilt_S;
    P2 = east_line_tilt_N;
    wind_proj = NaN(2,length(wind_u));
    wind_prin = NaN(1,length(wind_u));
    for t = 1 : length(wind_u)
       v = [wind_u(t) wind_v(t)];
       [wind_proj(:,t), wind_prin(:,t)] = project_vector_to_line(v, P1, P2);
    end
    ROTA = (P2-P1);
    P1C = P1; P2C = P1 - [-ROTA(2) ROTA(1)];
    current_proj = NaN(2,length(on_plat_u));
    current_prin = NaN(1,length(on_plat_u));
    for t = 1 : length(wind_u)
       v = [on_plat_u(t) on_plat_v(t)];
       [current_proj(:,t), current_prin(:,t)] = project_vector_to_line(v, P1C, P2C);
    end

    wind = wind_prin;
    current = current_prin;
end