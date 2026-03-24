function [emitter_dist, mask, Param] =...
    dataGen(Grid, Fluo, Pattern, plotfig, saveParam)
% Function that generates a mask and random emitter locations based on
% called pattern shape and parameters
%
% Inputs:
% Grid          struct
%    pxsize     scalar, size of pixels [nm]
%    pxnum      integer, amount of pixels on axis
% Fluo          struct
%    dens       scalar, emitter density on pattern [emitter/um^2]frandom
% Pattern       struct
%    shape      string, pattern shape: circle, annular, siemens, random
%    num        integer, number of patterns in mask
%    rmax       scalar array, outer radius of each pattern
%               (circle, annular) [px], format: [rmax1; ...; rmaxN;],
%               shape: [num,1]
%    rmin       scalar array, inner radius of each pattern (annular) [px]
%               format: [rmin1; ...; rminN;], shape: [num,1]
%    center     integer array, center position of pattern
%               (circle, annular) [px], format: [xpos1 ypos1; ...;
%               xposn yposn;], shape: [num, 2]
% plotfig       boolean, true to plot mask and emitter distribution in figs
% saveParam     boolean, true to save Param as Param.mat in current folder
%
% Outputs:
% emitter_dist  double array, emitter map, shape: [pxnum, pxnum]
% mask          boolean array, mask of pattern, shape: [pxnum, pxnum]
% Param         struct
%    pxsize     scalar, size of pixels [nm]
%    pxnum      integer, amount of pixels on axis
%    shape      string, pattern shape: circle, annular, siemens, random
%    num        integer, number of patterns in mask
%    rmax       scalar array, outer radius of each pattern
%               (circle, annular) [px], format: [rmax1; ...; rmaxN;],
%               shape: [num,1]
%    rmin       scalar array, inner radius of each pattern (annular) [px]
%               format: [rmin1; ...; rminN;], shape: [num,1]
%    center     integer array, center position of pattern (circle, annular)
%               [px], format: [xpos1 ypos1; ...; xposn yposn;],
%               shape: [num, 2]
%    emitternum integer, number of emitters within simulation area
%    pos        integer array, emitter positions [px], format:
%               [xpos1 ypos1; ...; xposn yposn;], shape: [emitternum, 2]
%

%% Parameter checks
if ~exist('plotfig', 'var')
    plotfig=false;
end
if ~exist('saveParam', 'var')
    saveParam=false;
end

if Pattern.shape=="circle" || Pattern.shape=="annular"
    if Pattern.num>size(Pattern.center,1)
        error("More patterns defined than center positions")
    elseif Pattern.num>size(Pattern.rmax,1)
        error("More patterns defined than outer radii")
    end
end
if Pattern.shape=="annular" && Pattern.num>size(Pattern.rmin,1)
    error("More patterns defined than inner radii")
end

%% Generating mask
x = 1:Grid.pxnum;
[x,y] = meshgrid(x);
mask=false(Grid.pxnum, Grid.pxnum);
emitter_dist = mask;
xpos=[];
ypos=[];

Param.pxnum = Grid.pxnum;
Param.pxsize = Grid.pxsize;
Param.shape = Pattern.shape;
pixel_area = (Grid.pxsize*1E-3)^2;

%% Shape generation
% random distributions in polar coordinates are done over r:sqrt([0,1])
% to ensure uniform distribution over pattern (see: disk point picking)

if Pattern.shape == "circle"
    % Generating mask and emitter locations for circle shape
    for i = 1:Pattern.num
        % Adding circle at each center, assigning true to all points in radius
        mask_temp=sqrt((x-Pattern.center(i,1)).^2 + ...
            (y-Pattern.center(i,2)).^2) <= Pattern.rmax(i);
        mask=mask+mask_temp;
        
        % Producing random emitter locations based on pattern parameters
        emitternum = round(pi*Pattern.rmax(i)^2*1E-3 * Fluo.dens);
        R=sqrt(rand(emitternum,1))*Pattern.rmax(i);
        theta=rand(emitternum,1)*2*pi;
        xpos=[xpos; Pattern.center(i,1) + R.*cos(theta)];
        ypos=[ypos; Pattern.center(i,2) + R.*sin(theta)];
    end
    
    
    % Saving mask parameters
    Param.center = Pattern.center;
    Param.rmax = Pattern.rmax;
    Param.num = Pattern.num;
    
elseif Pattern.shape == "annular"
    % Generating mask and emitter locations for annular shape
    for i = 1:Pattern.num
        % Adding circle at each center, assigning true to all points between radii
        circ_outer=sqrt((x-Pattern.center(i,1)).^2 +...
            (y-Pattern.center(i,2)).^2) <= Pattern.rmax(i);
        circ_inner=sqrt((x-Pattern.center(i,1)).^2 +...
            (y-Pattern.center(i,2)).^2) <= Pattern.rmin(i);
        mask=mask + (circ_outer & ~circ_inner);
        
        % Producing random emitter locations based on pattern parameters
        emitternum = round(pi*(Pattern.rmax(i)^2-Pattern.rmin(i)^2)*pixel_area...
            * Fluo.dens);
        R=sqrt(sqrt(rand(emitternum,1))*(Pattern.rmax(i)^2-Pattern.rmin(i)^2)+...
            Pattern.rmin(i)^2);
        theta=rand(emitternum,1)*2*pi;
        xpos=[xpos; Pattern.center(i,1) + R.*cos(theta)];
        ypos=[ypos; Pattern.center(i,2) + R.*sin(theta)];
    end
    
    % Saving mask parameters
    Param.center = Pattern.center;
    Param.rmax = Pattern.rmax;
    Param.rmin = Pattern.rmin;
    Param.num = Pattern.num;
    
elseif Pattern.shape == "siemens"
    % Generating mask and emitter locations for siemens star shape
    emitternum = round(pi*(Grid.pxnum/2)^2*pixel_area* Fluo.dens/2);
    
    % Determining mask based on radius and repeated angle
    [theta,R] = cart2pol(x-Grid.pxnum/2,y-Grid.pxnum/2);
    siemens = 1+sin(Pattern.num*theta);
    mask = (siemens>1)&(R<Grid.pxnum/2);
    
    % Generating emitter locations
    for i=0:Pattern.num-1
        R=sqrt(rand(round(emitternum/Pattern.num),1))*Grid.pxnum/2;
        theta=2*i + rand(round(emitternum/Pattern.num),1);
        xpos=[xpos; Grid.pxnum/2 + R.*cos(theta*pi/Pattern.num)];
        ypos=[ypos; Grid.pxnum/2 + R.*sin(theta*pi/Pattern.num)];
    end
    Param.num = Pattern.num;
    
elseif Pattern.shape == "random"
    % Calculating number of emitters based on given density and grid size
    emitternum = floor(Fluo.dens*(Grid.pxnum*Grid.pxsize*1E-3)^2);
    xpos = ceil(rand(emitternum, 1)*Grid.pxnum);
    ypos = ceil(rand(emitternum, 1)*Grid.pxnum);
elseif Pattern.shape == "segment"
    
    emitternum = 0;
    pixel_area = (Grid.pxsize*1E-3)^2;
    patchno = Pattern.num;
    L = Pattern.rmax;
    W = Pattern.rmin;
    offset = Pattern.center;
    theta = Pattern.theta ;
    
    for pn = 1:patchno
        [seg_x, seg_y, nPulses, mask] = createPatch(L(pn), W(pn), Fluo.dens, theta(pn), offset(pn,:),pixel_area, mask);
        emitternum = emitternum + nPulses;
        xpos = [xpos; seg_x];
        ypos = [ypos; seg_y];
        
    end
    
elseif Pattern.shape == "segment_movie"

elseif Pattern.shape == "microtubules_movie"
% Generating mask and emitter locations for random microtubules
    pixel_area = (Grid.pxsize*1E-3)^2;

    stick_mask = zeros(Grid.pxnum, Grid.pxnum);

    thickness = 5; % Adjust as needed
    
    % Make the line thicker
    stick_mask(:, Grid.pxnum / 2 + (Pattern.shiftmovie): (Grid.pxnum/2  + Pattern.shiftmovie + thickness - 1)) = 1;
     
    mask = Pattern.mask | stick_mask;

    emitternum = round(Grid.pxnum^2 * pixel_area * Fluo.dens);

    % Generate random coordinates within the square
    x_coords = rand(emitternum, 1) * (Grid.pxnum - 1); % Generate random x-coordinates
    y_coords = rand(emitternum, 1) * (Grid.pxnum - 1); % Generate random y-coordinates

    coordinates_matrix = [x_coords, y_coords];
    %coordinates_matrix = reshape(coordinates_matrix, Grid.pxnum, Grid.pxnum, []);
    idx = sub2ind(size(mask), ceil(x_coords), ceil(y_coords));
    whole_FOV = zeros(Grid.pxnum,Grid.pxnum);    % Filter emitter  lcoations based on the binary mask
    whole_FOV(idx) = 1;
    binary_mask_double = double(mask);
    result = binary_mask_double .* whole_FOV; % dot product element wise

    [row_indices, col_indices] = find(result);
    if plotfig
        % Plot the filtered emitter locations
        figure();
        scatter(col_indices, row_indices, 1, 'filled');
        xlim([0, Grid.pxnum]); % Set x-axis limits
        ylim([0, Grid.pxnum]); % Set y-axis limits
        title(sprintf('Filtered Distribution of %d points in a square', emitternum));
        xlabel('X-coordinate');
        ylabel('Y-coordinate');
    end
    xpos = col_indices;
    ypos = row_indices;    

elseif Pattern.shape == "microtubules"
% Generating mask and emitter locations for random microtubules
    pixel_area = (Grid.pxsize*1E-3)^2;
    maxAttempts = 5;
    attempt = 1;
    succes = false;

    while ~succes && attempt <= maxAttempts
        try
            [mask, ~, ~] = microtubules(Grid.pxnum, Grid.pxsize, Pattern.rmax, Pattern.num, plotfig);
            succes = true;
        catch ME
            % If an error occurs, display the error message and increment the attempt counter
            disp(['Attempt ', num2str(attempt), ' failed with error: ', ME.message]);
            attempt = attempt + 1;
            pause(1);  % Add a small pause before retrying
        end
    end
    emitternum = round(Grid.pxnum^2 * pixel_area * Fluo.dens);

    % Generate random coordinates within the square
    x_coords = rand(emitternum, 1) * (Grid.pxnum - 1); % Generate random x-coordinates
    y_coords = rand(emitternum, 1) * (Grid.pxnum - 1); % Generate random y-coordinates

    coordinates_matrix = [x_coords, y_coords];
    %coordinates_matrix = reshape(coordinates_matrix, Grid.pxnum, Grid.pxnum, []);
    idx = sub2ind(size(mask), ceil(x_coords), ceil(y_coords));
    whole_FOV = zeros(Grid.pxnum,Grid.pxnum);    % Filter emitter  lcoations based on the binary mask
    whole_FOV(idx) = 1;

    % Filter emitter  lcoations based on the binary mask
    binary_mask_double = double(mask);
    result = binary_mask_double .* whole_FOV; % dot product element wise

    [row_indices, col_indices] = find(result);
    

    if plotfig
        % Plot the filtered emitter locations
        figure();
        scatter(col_indices, row_indices, 1, 'filled');
        xlim([0, Grid.pxnum]); % Set x-axis limits
        ylim([0, Grid.pxnum]); % Set y-axis limits
        title(sprintf('Filtered Distribution of %d points in a square', emitternum));
        xlabel('X-coordinate');
        ylabel('Y-coordinate');
    end
    xpos = col_indices;
    ypos = row_indices;

elseif Pattern.shape == "mithocondria"
    pixel_area = (Grid.pxsize*1E-3)^2;
    try
        [mask_edge,mask_all] = mitochondria(Grid.pxnum, Grid.pxsize, Pattern.num);
        mask_in = mask_all - mask_edge;
        
    catch ME
    % If an error occurs, display the error message and increment the attempt counter
        disp(['Attempt to create mithocondria mask' ' failed with error: ', ME.message]);
    end
    
    emitternum = round(Grid.pxnum^2 * pixel_area * Fluo.dens);
    
    % Generate random coordinates for the edges
    x_coords = rand(emitternum, 1) * (Grid.pxnum - 1); % Generate random x-coordinates
    y_coords = rand(emitternum, 1) * (Grid.pxnum - 1); % Generate random y-coordinates
    
    coordinates_matrix = [x_coords, y_coords];
    %coordinates_matrix = reshape(coordinates_matrix, Grid.pxnum, Grid.pxnum, []);
    idx = sub2ind(size(mask_edge), ceil(x_coords), ceil(y_coords));
    whole_FOV = zeros(Grid.pxnum,Grid.pxnum);    % Filter emitter  lcoations based on the binary mask
    whole_FOV(idx) = 1;
    % Filter emitter  lcoations based on the binary mask
    binary_mask_double = double(mask_edge);
    result = binary_mask_double .* whole_FOV; % dot product element wise

   % % Generate random coordinates within the mito
    x_coords_in = rand(emitternum/5, 1) * (Grid.pxnum - 1); % Generate random x-coordinates
    y_coords_in = rand(emitternum/5, 1) * (Grid.pxnum - 1); % Generate random y-coordinates
    idx_in = sub2ind(size(mask_in), ceil(x_coords_in), ceil(y_coords_in));
    whole_FOV = zeros(Grid.pxnum,Grid.pxnum);    % Filter emitter  lcoations based on the binary mask
    whole_FOV(idx_in) = 1;
    % Filter emitter  lcoations based on the binary mask
    binary_mask_double = double(mask_in);
    result = result + binary_mask_double .* whole_FOV; % dot product element wise

    
    [row_indices, col_indices] = find(result);
    
    xpos = col_indices;
    ypos = row_indices;

elseif Pattern.shape == "microtubules_dynamic"
% Generating mask, emitter locations, and per-frame positions for
% dynamically fluctuating microtubules.
%
% Required extra Pattern fields:
%   Pattern.Dyn   struct passed to mt_fluctuations (sigma_angle, L_corr,
%                 drift_D, fps, cosa)
%
% Extra Param outputs:
%   Param.pos_perframe  [emitternum x frames x 2]  per-frame (y,x) positions
%   Param.mt_id         [emitternum x 1]            which MT each emitter belongs to

    pixel_area = (Grid.pxsize * 1e-3)^2;
    frames     = Pattern.Dyn.fps * Pattern.rectime;
    maxAttempts = 5;
    attempt = 1;
    succes  = false;

    while ~succes && attempt <= maxAttempts
        try
            [mask_frame1, mt_paths, mt_alpha0s] = microtubules( ...
                Grid.pxnum, Grid.pxsize, Pattern.rmax, Pattern.num, plotfig);
            succes = true;
        catch ME
            fprintf('microtubules attempt %d failed: %s\n  in %s line %d\n', ...
                attempt, ME.message, ME.stack(1).name, ME.stack(1).line);
            attempt = attempt + 1;
        end
    end
    if ~succes
        error('dataGen: microtubules failed after %d attempts', maxAttempts);
    end

    % Simulate fluctuations across all frames
    [paths_perframe, masks_stack] = mt_fluctuations( ...
        mt_paths, mt_alpha0s, frames, Grid.pxnum, Grid.pxsize, Pattern.Dyn, Pattern.rmax);

    % Seed emitters on frame-1 mask (same stochastic method as "microtubules")
    mask        = mask_frame1;
    emitternum  = round(Grid.pxnum^2 * pixel_area * Fluo.dens);
    x_coords    = rand(emitternum, 1) * (Grid.pxnum - 1);
    y_coords    = rand(emitternum, 1) * (Grid.pxnum - 1);
    idx         = sub2ind(size(mask), ceil(x_coords), ceil(y_coords));
    whole_FOV   = zeros(Grid.pxnum, Grid.pxnum);
    whole_FOV(idx) = 1;
    result      = double(mask) .* whole_FOV;
    [row_indices, col_indices] = find(result);

    xpos = col_indices;
    ypos = row_indices;

    % Assign each emitter to its nearest MT
    emitternum_actual = numel(xpos);
    mt_id = zeros(emitternum_actual, 1);
    for kk = 1:emitternum_actual
        ex = xpos(kk) * Grid.pxsize / 1000;  % convert px -> um
        ey = ypos(kk) * Grid.pxsize / 1000;
        best_mt   = 1;
        best_dist = Inf;
        for mi = 1:numel(mt_paths)
            wp = squeeze(mt_paths{mi}.waypoints);  % [2 x num_steps]
            dists = sqrt((wp(1,:) - ex).^2 + (wp(2,:) - ey).^2);
            d = min(dists);
            if d < best_dist
                best_dist = d;
                best_mt   = mi;
            end
        end
        mt_id(kk) = best_mt;
    end

    % For each emitter find its segment index and fractional position along that
    % segment on its assigned MT. Using a continuous fractional position prevents
    % multiple emitters from collapsing to the same waypoint (waypoints are ~75 px
    % apart, so snapping to the nearest waypoint would create sparse discrete spots).
    seg_id   = zeros(emitternum_actual, 1);
    seg_frac = zeros(emitternum_actual, 1);
    for kk = 1:emitternum_actual
        ex = xpos(kk) * Grid.pxsize / 1000;
        ey = ypos(kk) * Grid.pxsize / 1000;
        mi = mt_id(kk);
        wp = squeeze(mt_paths{mi}.waypoints);  % [2 x (N+1)]: wp(1,:)=x, wp(2,:)=y
        n_wp = size(wp, 2);
        best_seg  = 1;
        best_t    = 0;
        best_dist = Inf;
        for s = 1:(n_wp - 1)
            d      = wp(:, s+1) - wp(:, s);
            len_sq = d(1)^2 + d(2)^2;
            if len_sq < 1e-12
                t = 0;
            else
                t = ((ex - wp(1,s)) * d(1) + (ey - wp(2,s)) * d(2)) / len_sq;
                t = max(0, min(1, t));
            end
            dist = sqrt((ex - wp(1,s) - t*d(1))^2 + (ey - wp(2,s) - t*d(2))^2);
            if dist < best_dist
                best_dist = dist;
                best_seg  = s;
                best_t    = t;
            end
        end
        seg_id(kk)   = best_seg;
        seg_frac(kk) = best_t;
    end

    % Build pos_perframe [emitternum x frames x 2] in pixel coords (y, x).
    % Each emitter is placed at its fractional position along its assigned segment,
    % preserving continuous spacing along the MT as it moves.
    pos_perframe = zeros(emitternum_actual, frames, 2);
    px_per_um    = 1000 / Grid.pxsize;
    for f = 1:frames
        for kk = 1:emitternum_actual
            mi  = mt_id(kk);
            si  = seg_id(kk);
            t   = seg_frac(kk);
            wp  = paths_perframe{f, mi}.waypoints;
            n_wp = size(wp, 3);
            si0 = min(si,     n_wp);
            si1 = min(si + 1, n_wp);
            px  = wp(1,1,si0) + t * (wp(1,1,si1) - wp(1,1,si0));  % x [um]
            py  = wp(2,1,si0) + t * (wp(2,1,si1) - wp(2,1,si0));  % y [um]
            pos_perframe(kk, f, 1) = round(py * px_per_um);  % y → dim 1
            pos_perframe(kk, f, 2) = round(px * px_per_um);  % x → dim 2
        end
    end

    % Clamp to grid bounds
    pos_perframe(:,:,1) = max(1, min(Grid.pxnum, pos_perframe(:,:,1)));
    pos_perframe(:,:,2) = max(1, min(Grid.pxnum, pos_perframe(:,:,2)));

    % Store as temps; in_bound filtering happens below after Param.pos is set
    pos_perframe_dyn = pos_perframe;
    mt_id_dyn        = mt_id;

elseif Pattern.shape == "polygon"
% Generating mask and emitter locations for random polygon shape
    pixel_area = (Grid.pxsize*1E-3)^2;
    temp_xpos = cell(1, Pattern.num);
    temp_ypos = cell(1, Pattern.num);
    parfor i = 1:Pattern.num
        % Generate a random polygon
        avg_radius = ceil(rand() * (Pattern.rmax(i)- Pattern.rmin(i)) + Pattern.rmin(i)); % Random average radius between 50 and 300
        irregularity = rand(); % Random variance of the spacing of the angles between consecutive vertices between 0 and 1  
        spikiness = rand(); % Random variance of the distance of each vertex to the center of the circumference
        num_vertices = ceil(rand() * (128 - 16) + 16); % Random number of vertices between 16 and 128
        % roundness = rand() * (0.5 - 0.001) + 0.001; % Random roundness between 0.001 and 0.5
        % avg_radius = 100; % Average radius of the polygon
        % irregularity = 0.75; % Variance of the spacing of the angles between consecutive vertices
        % spikiness = 0.5; % Variance of the distance of each vertex to the center of the circumference
        % num_vertices = 32; % Number of vertices of the polygon
        % Create polygon
        points = generate_polygon(Pattern.center(i, :), avg_radius, irregularity, spikiness, num_vertices);

        % Create a mask based on the polygen
        mask_polygon = inpolygon(x, y, points(:, 1), points(:,2));
        
        % Combine the polygon mask with existing mask
        mask = mask | mask_polygon;

        % Determine how many emitters withing the polygon
        emitternum = round(polyarea(points(:, 1), points(:, 2)) * pixel_area * Fluo.dens);

        % Generate random emitter locations within the polygon
        nr_placed_emitter = 0;
        local_xpos = [];
        local_ypos = [];
        while nr_placed_emitter < emitternum
            % Generate random point within the bounding box
            random_x = (max(points(:,1)) - min(points(:,1))) * rand() + min(points(:,1));
            random_y = (max(points(:,2)) - min(points(:,2))) * rand() + min(points(:,2));

            % Check if point is inside polygon
            if inpolygon(random_x, random_y, points(:,1), points(:,2))
                local_xpos = [local_xpos; random_x];
                local_ypos = [local_ypos; random_y];
                nr_placed_emitter = nr_placed_emitter + 1;
            end 
        end
        temp_xpos{i} = local_xpos;
        temp_ypos{i} = local_ypos;
    end
    xpos = vertcat(temp_xpos{:});
    ypos = vertcat(temp_ypos{:});
    % Saving mask parameters
    Param.center = Pattern.center;
    Param.num = Pattern.num;
elseif Pattern.shape == "MTF"
    patchno = Pattern.num;
    L_all = Pattern.rmax;
    W_all = Pattern.rmin;
    offset = Pattern.center;
    mtf_strt = Grid.pxnum/2 - (sum(W_all(:))+ sum(offset(:)))/2; % define the start point if the mtf pattern
    cnt1 = ceil(mtf_strt);
    cnt2 = ceil(Grid.pxnum/2);
    if offset == 0
        for pn = 1:patchno
            W = W_all(pn);
            L = L_all(pn);
            segx = repmat([cnt2 - L : cnt2 + L]',[W,1]);
            segy = repmat((cnt1:cnt1+W-1)',[2*L+1,1]);
            cnt1 = cnt1 + 2*W;
            xpos = [xpos; segx];
            ypos = [ypos;segy];
        end
    else
        for pn = 1:patchno
            W = W_all(pn);
            L = L_all(pn);
            segx = repmat([cnt2 - L : cnt2 + L],[W,1]);
            segx = segx(:);
            segy = repmat((cnt1:cnt1+W-1)',[2*L+1,1]);
            mask(segx,segy) = 1;
            cnt1 = cnt1 + W + offset(pn);
            xpos = [xpos; segx];
            ypos = [ypos;segy];
            segx = [];
            segy = [];
        end
        
    end
    
else
    fprintf("Incorrect shape \n" + ...
        "Use one from the following (case-sensitive):\n" + ...
        "circle, annular, siemens, random \n")
    return
end

%% Emitter locations to map
xpos=ceil(xpos);
ypos=ceil(ypos);
in_bound = find(xpos>0& ypos>0& xpos<size(mask,1)& ypos< size(mask,2));

xclean=xpos(in_bound);
yclean=ypos(in_bound);
subscripts_clean = sub2ind(size(emitter_dist), xclean, yclean);
emitter_dist(subscripts_clean) = 1;

if Pattern.shape=="random"
    mask=emitter_dist;
end

Param.pos = [yclean, xclean];
Param.emitternum = size(xclean,1);

if Pattern.shape == "microtubules"
    Param.mask = mask;
end

if Pattern.shape == "microtubules_dynamic"
    Param.pos_perframe  = pos_perframe_dyn(in_bound, :, :);
    Param.mt_id         = mt_id_dyn(in_bound);
    Param.masks_stack   = masks_stack;
end

emitter_dist = double(emitter_dist);
mask = logical(mask);

if plotfig
    figure()
    title("Pattern mask")
    imshow(mask,'InitialMagnification','fit')
    figure()
    title("Emitter distribution")
    imshow(emitter_dist,'InitialMagnification','fit')
end

if saveParam
    save("Param_dataGen.mat", "Param")% path to save the file should be also inpt
end


end

function [seg_x,seg_y,nPulses, mask] = createPatch(L, W, dPulses, theta, offset, pixel_area, mask)
%L:length, W:width

sample_area = 4*L*W*pixel_area; % in [um^2]
nPulses = round(dPulses * sample_area); clear sample_area;

v = [W*(2*rand(nPulses,1)-1), L*(2*rand(nPulses,1)-1)];

% Angles
cot = cos(theta);
sit = sin(theta);
%     cent_tmp = [(L/2*sit + W/2*cot),(L/2*cot - W/2*sit)];

% compute rotated coordinates
x = cot * v(:,1) - sit * v(:,2);
y = sit * v(:,1) + cot * v(:,2);
y = ceil((offset(2) ) + y);
x = ceil((offset(1) ) + x);
seg_x = x(x>0 & y>0);
seg_y = y(x>0 & y>0);
[meshx, meshy] = meshgrid(-W:0.2:W,-L:0.5:L);
bound_x = ceil(cot * meshx(:) - sit * meshy(:) + offset(1));
bound_y = ceil(sit * meshx(:) + cot * meshy(:) + offset(2));
in_bound = find(bound_x>0& bound_y>0& bound_x<size(mask,1)& bound_y< size(mask,2));
idx = sub2ind(size(mask), bound_x(in_bound), bound_y(in_bound));
mask(idx) = 1;

end