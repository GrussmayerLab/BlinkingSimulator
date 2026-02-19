% From the paper of DBlink, a mithocondria simulator, dynamic part is
% integrated in blinkPSF function
% https://github.com/alonsaguy/DBlink/blob/main/demo/DataHandlers.py
% TU Delft
% Grussmayer Lab
%
% Miyase Tekpinar

%function mito_mask = mithocondria(pxnum, pxsize, num_of_mito, R_range, P_range)
pxnum = 500
pxsize = 10 % nm
num_of_mito = 10
R_range = [2 8] % um
P_range = [30 60]
% create an empty matrix for the dynamic mask

mito_mask = zeros(pxnum, pxnum, 'uint8');

min_polygon_pts = P_range(1);
max_polygon_pts = P_range(2);
R_list = randi(R_range.*1000./pxsize, num_of_mito, 1);

%for i = 1:num_of_mito
i = 1
R = R_list(i);
% Create blank polygon patch
patch_size = 2 * R + 1;
curr_polygon = zeros(patch_size, patch_size);

% Number of polygon points
num_of_polygon_pts = randi([min_polygon_pts, max_polygon_pts]);

% Generate sinusoidal radius variation
phase = (0:num_of_polygon_pts-1) * 2 * pi / num_of_polygon_pts + 2 * pi * rand();
random_range = randi([floor(R / 2), R - 3]);
random_radius = randi([2, 5], 1, num_of_polygon_pts) + abs(random_range * (sin(phase).^20));

angle = (0:num_of_polygon_pts-1) * 2 * pi / num_of_polygon_pts;
x = R + round(random_radius .* cos(angle));
y = R + round(random_radius .* sin(angle));

% Convert to mask using polygon coordinates
mask = poly2mask(x, y, patch_size, patch_size);

figure
imagesc(mask)

%end

%end