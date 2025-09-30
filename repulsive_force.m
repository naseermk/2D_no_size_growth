function forcewall = repulsive_force(coords, R_wall, rad, k, nPart)
    % Default spring constant k if not provided
    % if nargin < 5
    %     k = 100;
    % end

    forcewall = zeros(size(coords));
    for part=1:nPart 
    dist_from_origin = norm(coords(:,part));
    overlap = (rad(part,1) + dist_from_origin) - R_wall;
    
    if overlap > 0
        % Force is proportional to the overlap
        direction(:,part) = coords(:,part) / dist_from_origin;  % Normalized direction away from the wall
        forcewall(:,part) = -k * overlap * direction(:,part);  % Hookean repulsive force
    else
        forcewall(:,part) = [0.0; 0.0];  % No force if there's no overlap
    end
    end
end