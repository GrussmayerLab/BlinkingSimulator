function points = generate_polygon(center, avg_radius, irregularity, spikiness, num_vertices)
    % Start with the center of the polygon at center, then create the
    % polygen by sampling points on a circle around the center.
    % Random noise is added by varying the angular spacing between
    % sequential points, and by varying the radial distance of each point
    % from the center.

    % Parameter check
    if irregularity < 0.0 || irregularity > 1.0
        error('Irregularity must be between 0 and 1');
    end
    if spikiness < 0.0 || spikiness > 1.0
        error('Spikiness must be between 0 and 1');
    end

    % Calculate irregularity in radians
    irregularity = irregularity * 2 * pi / num_vertices;

    % Adjust spikiness to fit the range of radii
    spikiness = spikiness * avg_radius;

    % Generate random angle steps
    angle_steps = random_angle_steps(num_vertices, irregularity);

    % Initialize points array
    points = zeros(num_vertices, 2);

    % Generate points
    angle = rand() * 2 * pi; % Random starting angle

    for i = 1:num_vertices
        % Generate random radius
        radius = clip(normrnd(avg_radius, spikiness), 0, 2 * avg_radius);

        % Calculate point coordinates
        points(i, :) = [center(1) + radius * cos(angle), ...
                        center(2) + radius * sin(angle)];

        % Update angle
        angle = angle + angle_steps(i);
    end

    points(end, :) = points(1, :);
end

function angles = random_angle_steps(steps, irregularity)
    % Generate n angle steps
    angles = zeros(steps, 1);
    lower = (2 * pi / steps) - irregularity;
    upper = (2 * pi / steps) + irregularity;
    cumsum = 0;
    for i = 1:steps
        angle = rand() * (upper - lower) + lower;
        angles(i) = angle;
        cumsum = cumsum + angle;
    end

    % Normalize the steps so that point 0 and point n+1 are the same
    cumsum = cumsum / (2 * pi);
    for i = 1:steps
        angles(i) = angles(i) / cumsum;
    end 
end

function clipped =  clip(value, lower, upper)
    % Given an internal, values outside the interval are clipped to the
    % interval edges.
    clipped = min(upper, max(value, lower));
end