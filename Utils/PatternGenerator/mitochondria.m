% From the paper of Brenner, Benjamin, et al. 
% "Quantifying nanoscopic alterations associated with mitochondrial dysfunction using three-dimensional single-molecule localization microscopy." 
% Biomedical optics express 15.3 (2024): 1571-1584.
% https://github.com/FOIL-NU/Mitochondria
% TU Delft
% Grussmayer Lab
%
% Miyase Tekpinar

% The following code simulates 2D mitochondria model as random,
% tube-like chains with elliptical cross sections
% builds a binary 3D volume(or 2D) : mito_viewable
% computes edge-maps per Z-slice (mito_edge) for visualizations
% sprinkles "epitopes"/points along the chains (dependent on dens and
% ep_dens) and returnd their x,y,z lists in (tempx, tempy, zpos) and
% per-point heterogenity value

function [mito_edge_2D, mito_viewable_2D] = mitochondria(grid_size, grid_px_nm, numChains)

% INPUTS of original function, simplified for our purpose to only 3 inputs
%dens: probability that a voxel (or a point event) is kept when stamping; controls sparsity of placed “epitopes”.
%px: pixel size in µm/pixel (appears to be used with a lot of nm↔µm conversions).
%numChains: number of mitochondria to simulate.
%anti_length: "antibody length” in µm(?) then converted to pixels; used to introduce a random lateral shift of epitope positions around the chain (“lateral anti-shift” block).
%mito_diam: target mitochondrial diameter in µm, converted to pixels.
%ep_dens: step spacing along the chain (epitope density). In the code it%s later forced to 1 (bug/override).
%FOV: field of view in µm.
%mito_length: target chain length in µm; affects number of steps (numVerts).
%heterogeneity: 0–1 factor controlling how variable the chain length is (used to randomize numVerts).
%Units are messy but the intent is: convert physical inputs (µm/nm) to pixels using px (µm/pixel) and some internal magnification factors.

% OUTPUTS
%mito_viewable (logical sizee×sizee×sizee_ax2): the 3D binary volume of simulated mitochondria (magnified grid).
%mito_edge (size?): intended to be a stack of 2D edge maps per Z slice.
%mito and mito2: sparse random voxels corresponding to epitopes on two grids (one magnified, one coarse).
%tempx, tempy, zpos: coordinate lists for epitopes in the coarse grid (roughly the original resolution).
%spec_hetr: random per-point values (could represent intensity/heterogeneity).


 % default input to debug
% grid_size = 1280; %px
% grid_px_nm = 10; %nm
mito_length_um = [0.5 3]; %it can change between 0.5 um to 10 um
out_dim = 3; % 2D dimension does not work properly
% numChains=10; %number of mitochondria
%mag = 10;
anti_length_nm = 20;
mito_diam_um = 0.5;

grid_px_nm_ax = grid_px_nm*1;

Nx = grid_size; % # pixels in x
Ny = grid_size; % # pixels in y
if out_dim == 3
    Nz = round(100/(grid_px_nm_ax)); % the axial extent is default 3 um - 30000
else
    Nz = 1;
end

mito_viewable = gpuArray.false(Ny, Nx, Nz);
mito_edge     = gpuArray.false(Ny, Nx, Nz);
mito          = gpuArray.false(Ny, Nx, Nz);          % voxel "epitope” volume
% mito2         = gpuArray.false(round(Ny/mag), round(Nx/mag), Nz); % coarse grid
mitolen_px = unifrnd(mito_length_um(1), mito_length_um(2),[1, numChains])* 1000/ grid_px_nm;

anti_len_vox   = anti_length_nm/grid_px_nm; % anti_length_nm = 20nm in original script
mito_diam_vox  = mito_diam_um*1000/grid_px_nm; % mito_diam_um is 0.5 in original script

% The parameters experimentally figured in the original publication: persistence lengths in lateral and axial : 0.6 and 4.8 um
% in addition mito can be elongated in different levels or compact, so the lenght can
% vary: 4um, 1.5 um, or 0.65 um
% 

persis_len_lateral = 600/grid_px_nm;
persis_len_axial = 4800/grid_px_nm;


% define a mitolen array that holds the length of each mito, initially is a
% fixed size for all mito in each FOV
mitolen_list = ones(1, numChains).* mitolen_px;
ellipsoid_stepsize = round(100/grid_px_nm); % in the paper it is stated the initial radius of each ellipsoid was 0.325 um (in both lateral and axial)
% lateral and axial radii at each point determined independently? 

eps_dens = 1; % or 14.89; %1 epitope/16 nm

% outputs (point lists)
tempx = []; tempy = []; tempz = [];

for chin = 1:numChains
    tic
    blank = false(Ny, Nx, Nz);

    % number of points to determinde radius along the length of mito
    numVerts = round(mitolen_list(chin)/ellipsoid_stepsize);
    % position of the mito is defined % start position near the center
    P = [ randi([round(0.125*Nx), round(0.875*Nx)]), ...
          randi([round(0.125*Ny), round(0.875*Ny)]), ...
          randi([round(0.45*Nz) , round(0.55*Nz)]) ];

    theta = 2*pi*rand;         % in-plane
    phi   = 0;                 % out-of-plane (enable if you want Z meander)
    
    r1 = mito_diam_vox/2 * (1 + 0.1*randn);
    r2 = mito_diam_vox/2 * (1 + 0.1*randn);
    tic
    for k = 1:numVerts
        % keep radii within bounds
        r1 = max(min(r1 + 0.5*randn, mito_diam_vox), mito_diam_vox/4);
        r2 = max(min(r2 + 0.5*randn, mito_diam_vox), mito_diam_vox/4);
        % enforce not-too-disparate axes
        if r1 < r2/2, r1 = r2/2; end
        if r2 < r1/2, r2 = r1/2; end

        % persistent random walk
        dtheta = sqrt(1/(2*persis_len_lateral))*(rand-0.5);
        dphi   = sqrt(1/(2*persis_len_axial))*(rand-0.5);
        theta = theta + dtheta*ellipsoid_stepsize; %Idk why we multiply it with ellipsoid step size

        rand_disp = (ellipsoid_stepsize*eps_dens);
        dir =  [cos(theta), sin(theta), sin(phi)];
        Pnew = P + rand_disp .* dir;

        % bounds: stop this chain if out of volume
        if Pnew(1) < 2 || Pnew(2) < 2 || Pnew(1)>Nx-1 || Pnew(2)>Ny-1 || Pnew(3)>Nz-1
            break;
        end
        P = Pnew;
        
        % antibody/lateral offset
        lateral = anti_len_vox * sqrt(rand);   % radius sampling
        ang     = 2*pi*rand;
        off     = [lateral*cos(ang), lateral*sin(ang), anti_len_vox*(2*rand-1)];

        C = round(P + off);

        % stamp an ellipsoid (requires your crop_sphere/crop_ellipsoid)
        mask = crop_sphere(Ny, Nx, Nz, C(1), C(2), C(3), r1, r2);
        blank = blank | mask;

        mito(C(2), C(1), C(3)) = true;

        %         % record low-res coordinates
        % tempx(end+1,1) = C(1)/mag;
        % tempy(end+1,1) = C(2)/mag;
        % tempz(end+1,1) = C(3);              % keep same Z here

    end
    toc
        % merge this chain into the master volume
    newvox = blank & ~mito_viewable;
    mito_viewable = mito_viewable | newvox;

    % per-slice edges
    for z = 1:Nz
        mito_edge(:,:,z) = gather(mito_edge(:,:,z)) | edge(blank(:,:,z), 'canny');
    end

    toc
end

% jitter & heterogeneity vectors
% zpos      = 0.01*randn(size(tempx));      % tiny Z jitter (arbitrary)
% spec_hetr = randn(size(tempx));           % per-point feature



% for z = 1:size(mito_viewable,3)
%     figure
%     imagesc(mito_viewable(:,:,z)); title(sprintf('Z = %d', z));
%     drawnow;
% end

% 
% imagesc(mito_viewable(:,:,1)); title(sprintf('Z = %d', 200));
% figure
% figure
% imagesc(mito_viewable(:,:,end)); title(sprintf('Z = %d', size(mito_viewable,3)));

mito_edge_2D = gather(sum(mito_edge,3));

mito_viewable_2D = gather(sum(mito_viewable,3));

end % end of the function