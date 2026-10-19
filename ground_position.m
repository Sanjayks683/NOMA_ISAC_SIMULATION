function xy = ground_position(cfg, r, u)
% GROUND_POSITION Horizontal position [x; y] (m, world frame) of a ground
%   point seen at slant range r and array direction cosine u, from the UAV's
%   known position and altitude: y_arr = r*u along the array axis and
%   x_arr = sqrt(r^2 - h^2 - y_arr^2) along the boresight. Columns per input.
    h = cfg.uav_pos(3);
    y_arr = r(:).' .* u(:).';
    x_arr = sqrt(max(r(:).'.^2 - h^2 - y_arr.^2, 0));
    xy = cfg.uav_pos(1:2) + cfg.array_boresight(1:2) * x_arr + cfg.array_axis(1:2) * y_arr;
end
