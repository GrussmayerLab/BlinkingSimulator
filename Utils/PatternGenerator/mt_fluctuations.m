function [paths_perframe, masks_stack] = mt_fluctuations(paths, path_alpha0s, frames, grid_size, pixel_size, Dyn, diameter_tubes)
% Simulate whole-body shape fluctuations of microtubules across frames.
%
% Each segment angle evolves as a spatially-correlated random walk: a
% Gaussian-smoothed noise is added to all angles each frame. Segments far
% apart along the chain fluctuate semi-independently; nearby segments move
% together (controlled by Dyn.L_corr). An optional whole-MT rigid-body
% Brownian drift can also be enabled.
%
% Inputs:
%   paths        cell array of path structs from microtubules.m
%                Each struct has fields: waypoints, angles, vstep, start
%   path_alpha0s [1 x num_MT] initial orientation of each MT [rad]
%   frames       integer, total number of frames
%   grid_size    integer, pixel count on axis (same as Grid.pxnum)
%   pixel_size   scalar, size of pixels [nm] (same as Grid.pxsize)
%   Dyn          struct with dynamics parameters:
%     .sigma_angle  equilibrium std of angle fluctuations [rad] (OU amplitude)
%                   Suggested: 0.04-0.15 for visible motion
%     .L_corr       correlation length along chain [segments]
%                   Suggested: 5-20; larger = smoother bending
%     .drift_D          lateral diffusion of whole MT [um^2/s], 0 to disable
%     .motor_speed      directed motor-driven speed [um/s], 0 to disable
%                       Each MT gets a random ± direction; range 0.3–1.5 um/s
%                       mimics kinesin/dynein-driven gliding.
%     .motor_along_axis if true (default), each MT moves along its own long
%                       axis; if false, a random fixed direction is assigned.
%     .fps              frames per second
%     .cosa             collinearity bound (default 0.85, same as microtubules.m)
%     .tau_relax        mean-reversion time [s] (default 1e9 s ≈ random walk)
%                   Suggested: 1-10 s for physically realistic MT fluctuations.
%                   sigma_angle is the EQUILIBRIUM std; shape reverts to the
%                   initial MT geometry with this relaxation time.
%   diameter_tubes  integer, tube diameter in pixels (same as microtubules.m)
%
% Outputs:
%   paths_perframe  {frames x num_MT} cell array of path structs per frame
%   masks_stack     [grid_size x grid_size x frames] uint8 binary masks

num_MT = numel(paths);
pixel_size_um = pixel_size / 1000;  % convert nm to um
dt = 1 / Dyn.fps;

if ~isfield(Dyn, 'cosa')
    Dyn.cosa = 0.85;
end
angle_bound = acos(Dyn.cosa);  % max absolute angle per segment

% OU relaxation time: default to very large value → near-pure random walk
if ~isfield(Dyn, 'tau_relax')
    Dyn.tau_relax = 1e9;  % [s]  effectively no mean-reversion
end

paths_perframe = cell(frames, num_MT);
masks_stack    = false(grid_size, grid_size, frames);

% Build smoothing kernel for spatial correlation along chain
kernel_half = ceil(3 * Dyn.L_corr);
kernel_x    = -kernel_half : kernel_half;
kernel      = exp(-0.5 * (kernel_x / Dyn.L_corr).^2);
kernel      = kernel / sum(kernel);

% Per-MT drift state: current accumulated offset [px]
drift_offset = zeros(num_MT, 2);

% Per-MT motor velocity [px/frame] — constant directed transport
motor_vel = zeros(num_MT, 2);
if isfield(Dyn, 'motor_speed') && Dyn.motor_speed > 0
    speed_px     = Dyn.motor_speed * dt / pixel_size_um;  % um/s → px/frame
    along_axis   = ~isfield(Dyn, 'motor_along_axis') || Dyn.motor_along_axis;
    for i = 1:num_MT
        if along_axis
            theta = path_alpha0s(i);         % move along MT's own long axis
        else
            theta = rand() * 2 * pi;         % random fixed direction
        end
        dir = [cos(theta), sin(theta)];
        if rand() > 0.5, dir = -dir; end     % random plus/minus end choice
        motor_vel(i, :) = speed_px * dir;
    end
end

% OU decay and noise amplitude (frame-rate-dependent, computed once)
% For theta(t+dt) = decay*theta(t) + (1-decay)*theta_mean + sigma_noise*xi,
% equilibrium variance equals sigma_angle^2 when sigma_noise^2 = sigma_angle^2*(1-decay^2).
decay       = exp(-dt / Dyn.tau_relax);            % scalar in (0,1]
sigma_noise = Dyn.sigma_angle * sqrt(1 - decay^2); % per-step noise std

% Working copy of angles and starts (updated each frame)
current_angles = cell(num_MT, 1);
current_starts = zeros(num_MT, 2);
for i = 1:num_MT
    current_angles{i} = paths{i}.angles;
    current_starts(i, :) = paths{i}.start';
end

% Reference angles: OU process reverts to these (initial MT shape is the mean)
mean_angles = cell(num_MT, 1);
for i = 1:num_MT
    mean_angles{i} = paths{i}.angles;
end

for f = 1:frames

    mask_f    = zeros(grid_size, grid_size, 'uint8');
    temp_tube = zeros(grid_size, grid_size, 'uint8');

    for i = 1:num_MT
        n_segs = numel(current_angles{i});

        %% 1. Perturb angles with spatially-correlated OU noise
        % theta(t+dt) = decay * theta(t) + (1-decay) * theta_mean + sigma_noise * xi_smooth
        raw_noise = randn(1, n_segs) * sigma_noise;
        if n_segs > 1
            smooth_noise = conv(raw_noise, kernel, 'same');
        else
            smooth_noise = raw_noise;
        end
        new_angles = decay       * current_angles{i} ...
                   + (1 - decay) * mean_angles{i} ...
                   + smooth_noise;

        % Clamp to collinearity constraint
        new_angles = max(min(new_angles, angle_bound), -angle_bound);
        current_angles{i} = new_angles;

        %% 2. Whole-MT rigid-body translation: Brownian drift + directed motor
        if Dyn.drift_D > 0
            sigma_drift        = sqrt(2 * Dyn.drift_D * dt) / pixel_size_um;  % [px]
            drift_offset(i, :) = drift_offset(i, :) + randn(1, 2) * sigma_drift;
        end
        if any(motor_vel(i, :))
            drift_offset(i, :) = drift_offset(i, :) + motor_vel(i, :);
        end

        %% 3. Recompute waypoints from updated angles
        start_drifted = paths{i}.start + drift_offset(i, :)';
        Xi = angles_to_waypoints(path_alpha0s(i), current_angles{i}, ...
                                  paths{i}.vstep, start_drifted);

        %% 4. Store path struct for this frame
        p.waypoints = Xi;
        p.angles    = current_angles{i};
        p.vstep     = paths{i}.vstep;
        p.start     = start_drifted;
        paths_perframe{f, i} = p;

        %% 5. Rasterize to mask (reuse same logic as microtubules.m)
        refine_factor = 8;
        xy_ref  = refine_points(Xi, refine_factor);
        xy_tube = int32(xy_ref / pixel_size_um);

        for j = 1:size(xy_tube, 1)
            r = xy_tube(j, 1);
            c = xy_tube(j, 2);
            if r >= 1 && r <= grid_size && c >= 1 && c <= grid_size
                temp_tube(r, c) = 1;
            end
        end

        if diameter_tubes == 0
            thickness = randi([1, 4]);
        else
            thickness = diameter_tubes;
        end
        se        = strel('square', thickness);
        temp_tube = imdilate(temp_tube, se);
        mask_f    = mask_f | temp_tube;
        temp_tube = zeros(grid_size, grid_size, 'uint8');
    end

    masks_stack(:, :, f) = mask_f;
end
end


%% ---- local helper (copy of refine_points from microtubules.m) -----------
function xy_refined = refine_points(xy, Nr)
    xy_prev = squeeze(xy(:,1,:));
    for i = 1:Nr
        xy_refined = [];
        xy_refined = [xy_refined; xy_prev(:, 1)];
        for j = 1:size(xy_prev, 2)-1
            xy_extrap  = (xy_prev(:,j) + xy_prev(:,j+1)) / 2;
            xy_refined = cat(2, xy_refined, xy_extrap);
            xy_refined = cat(2, xy_refined, xy_prev(:, j+1));
        end
        xy_prev = xy_refined;
    end
    xy_refined = fliplr(xy_refined');
end
