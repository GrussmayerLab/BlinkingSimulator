% From the paper of DBlink, a microtubules generator that is based on the
% physical model of the paper: Shariff A, Murphy RF, Rohde GK.
% A generative model of microtubule distributions, and indirect 
% estimation of its parameters from fluorescence microscopy images.
% Cytometry A. 2010; 77(5): 457 - 66. 
% 
% TU Delft
% Grussmayer Lab
%
% Jelle Komen

function [tubels_mask, paths, path_alpha0s] = microtubules(grid_size, scale, diameter_tubes, tubules, plot_figure)
    
    % constants setup
    padded_FOV_size = 0; %[um]
    pixel_size = scale / 1000; %[um]
    obs_size = grid_size; %pixels
    FOV_size = obs_size * pixel_size - (2 * padded_FOV_size); %[um]

    % Random number of microtubules
    N = tubules;

    % step size
    gamma = 0.75; %[um]

    % Collinearity parameter
    cosa = 0.85;

    % mean microtubule length
    mean_length = 10; %[um]% 

    % std microtubule length
    std_length = 7; %[um]% originally 5
    % initialize paths list
    paths = {};
    path_alpha0s = [];

    % maximal and minimal microtubule length
    max_length = 20; %originally 5 * std_length;
    min_length = 3.2; %originally 2 * std_length;
    fprintf("Generating %d microtubules\n", N);
    for i = 1:N
        Xi = [];
        % random starting point and shift
        X0i = padded_FOV_size + rand(2, 1) * FOV_size;
        while any(X0i >= padded_FOV_size + FOV_size - pixel_size) || any(X0i < padded_FOV_size - pixel_size)
            X0i = padded_FOV_size + rand(2, 1) * FOV_size;
        end
        % sample a random orientation for elongation
        alpha0 = rand() * 2 * pi;
        % sample a length for the current microtubule
        lengthi = max(min(mean_length + std_length * randn(), max_length), min_length); % originally rand is used instead randn

        % elongate untill length is achieved
        Xni = X0i;
        Xi = cat(3, Xi, X0i);
        vni = [cos(alpha0); sin(alpha0)];
        lenthni = 0;
        angles_i = [];
        vstep_i  = [];

        while lenthni <= lengthi
            % Sample a direction satisfying the stiffness constraint
            alphai = -acos(cosa) + 2 * acos(cosa) * rand();

            % Generate a new direction vector
            vni = [cos(alphai), sin(alphai); -sin(alphai), cos(alphai)] * vni;

            % Take a step in this direction
            step_size = rand() * (gamma - 0.5) + 0.5;
            Xni = Xni + vni * step_size;

            % Length so far
            lengthi = lengthi + step_size;

            % Store angle and step size for this segment
            angles_i = [angles_i, alphai];
            vstep_i  = [vstep_i,  step_size];

            if any(Xni >= padded_FOV_size + FOV_size) || any(Xni < padded_FOV_size - pixel_size)
                break;
            end

            % Store the path
            Xi = cat(3, Xi, Xni);
        end
        % Store the microtubule with its angle sequence
        path_struct.waypoints = Xi;
        path_struct.angles    = angles_i;
        path_struct.vstep     = vstep_i;
        path_struct.start     = X0i;
        paths{end + 1} = path_struct;
        path_alpha0s(end + 1) = alpha0;

        if plot_figure == true
            % Plot resulting microtubules for visualization
            wp = squeeze(path_struct.waypoints);  % always [2 x num_waypoints]
            plot(wp(1, :), wp(2, :));
            hold on;
        end
        % randomly add parallel microtubules
        probabilities = [0.05, 0.05, 0.05, 0.1, 0.25, 0, 0.25, 0.1, 0.05, 0.05, 0.05];

        if(rand() < 0.05)
            X2i_list = [];
            shift = datasample(-5:5, 2, 'Weights', probabilities) * pixel_size;
            for j = 1:size(Xi, 3)
                if Xi(1, j) + shift(1) > (padded_FOV_size + FOV_size) || Xi(1, j) + shift(1) < 0 || ...
                        Xi(2, j) + shift(2) > (padded_FOV_size + FOV_size) || Xi(2, j) + shift(2) < 0
                    break;
                end

                X2i_list = cat(3, X2i_list, (path_struct.waypoints(:,:,j) + shift(:)));
            end
            if ~isempty(X2i_list)
                par_struct.waypoints = X2i_list;
                par_struct.angles    = angles_i;
                par_struct.vstep     = vstep_i;
                par_struct.start     = X0i + shift(:);
                paths{end + 1} = par_struct;
                path_alpha0s(end + 1) = alpha0;
            end
        end
    end

    if plot_figure == true
        title(num2str(i));
        xlabel("x[um]");
        ylabel("y[um]");
        xlim([0, obs_size * pixel_size]);
        ylim([0, obs_size * pixel_size]);
    end
    
    % refined pixel size, needs to be decided
    refine_factor = 8;

    % Generate resulting image
    imtubes = zeros(grid_size, grid_size, 'uint8');
    temp_tubes = zeros(grid_size, grid_size, "uint8");
    for i = 1:length(paths)
        % Current microtubule path
        xy_ref = refine_points(paths{i}.waypoints, refine_factor);
        xy_tube = int32(xy_ref / (pixel_size));
        % Project locations on the grid and set corresponding pixels to 1
        for j = 1:size(xy_tube, 1)
            try
                temp_tubes(xy_tube(j, 1), xy_tube(j, 2)) = 1;
            catch
                continue;
            end
        end
        if diameter_tubes == 0
            thickness = randi([1, 4]); % microtubules can have a diameter of 10 nm up to 40 nm
        else
            thickness = diameter_tubes;
            %randi([diameter_tubes, diameter_tubes+1]);
        end
        % Randomly or staticly scale the microtubules thickness
        temp_tubes = dilate_lines(temp_tubes, thickness);
        imtubes = imtubes | temp_tubes;
        temp_tubes = zeros(size(temp_tubes));
    end

    if plot_figure == true
        % Plot resulting microtubules for visualizations
        figure;
        imshow(imtubes, [0, 1]);
        set(gca, 'YDir', 'normal');
        title('Microtubules Visualization');
        xlabel('X');
        ylabel('Y');
        colormap(gray);
        colorbar;
    end

    tubels_mask = imtubes;
end

function xy_refined = refine_points(xy, Nr)
    % Function refines a set of points Nr times using iterative mean interpolation
    xy_prev = squeeze(xy(:,1,:));

    for i = 1:Nr
        xy_refined = [];
        xy_refined = [xy_refined; xy_prev(:, 1)];
        for j = 1:size(xy_prev, 2)-1
            % Extrapolated set of points
            xy_extrap = (xy_prev(:,j) + xy_prev(:,j+1)) / 2;
            % Add the extrapolated points to the refined set of points
            xy_refined = cat(2, xy_refined, xy_extrap);
            xy_refined = cat(2, xy_refined, xy_prev(:, j+1));
        end
        % Update the previous set of points
        xy_prev = xy_refined;
    end

    xy_refined = fliplr(xy_refined');
end

function thickened_matrix = dilate_lines(matrix, line_thickness)
    se = strel('square', line_thickness);
    thickened_matrix = imdilate(matrix, se);
end