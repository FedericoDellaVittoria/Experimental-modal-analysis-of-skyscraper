function [Gw_cut, vector_idx_sensors] = find_sensors(columns, G, idx_peak, mode, vector_threshold)
arguments (Input)
    columns
    G
    idx_peak
    mode
    vector_threshold
end

arguments (Output)
    Gw_cut
    vector_idx_sensors
end

toll = pi/4;

lim_inf = pi/2 - toll;
lim_sup = pi/2 + toll;

vector_idx_sensors = [];

for j = 1:columns

    if abs(G(idx_peak(mode), j)) > vector_threshold(mode) && angle(G(idx_peak(mode), j)) >= lim_inf && angle(G(idx_peak(mode), j)) <= lim_sup

         vector_idx_sensors = [vector_idx_sensors j];
    end
end

Gw_cut = G(:, vector_idx_sensors);

end