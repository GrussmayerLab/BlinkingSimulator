function [blinkpsf_clean, blinkpsf_noisy] = bgGen_Cam_v2(blink_clean, Cam, Grid, Optic, subseq, useGPU)
%
% Inputs:
% Cam           struct
%    Qgain      scalar, # of electrons per incoming photon
%    readout    scalar, root mean square (randn between 0 and 1 -> ...
%               multiply by readout noise)
%    thermal    scalar, # of electrons per pixel per frame at ambient air
%               (+20°C)
%    dark current
%    type       sCMOS or EMCCD
%    map        path to sCMOS calibration map
% Grid          struct
%    pxsize     scalar, size of pixels [nm]
%    pxnum      integer, amount of pixels on axis
% Optic         struct
%    downfactor integer, downscaling factor: sample/microscopy pixelnum
%    fwhm_psf   scalar, FWHM of optics PSF [nm]
%    fwhm_out   scalar, FWHM of out-of-focus PSF [nm]
%    bgval      integer, number of photons as background noise
%    w_gauss    scalar, ratio of gaussnoise/signal
%
% camnoise      boolean, true to use noise calculated from camera data
%               false to use w_gauss * random normal distribution
% plotfig     boolean, true to plot blinking video
% saveParam     boolean, true to save Param as Param.mat in current folder
%
%
% Outputs:
% blinkvid      double array, blinking video, shape: ...
%               [pxnum/downfactor, pxnum/downfactor, frames]
% Param         struct
%    downfactor integer, downscaling factor: sample/microscopy pixelnum
%    fwhm_psf   scalar, FWHM of optics PSF [nm]
%    fwhm_out   scalar, FWHM of out-of-focus PSF [nm]
%    bgval      integer, number of photons as background noise
%    w_gauss    scalar, ratio of gaussnoise/signal
%    Qgain      scalar, # of electrons per incoming photon
%    readout    scalar, root mean square (randn between 0 and 1 -> ...
%               multiply by readout noise)
%    thermal    scalar, # of electrons per pixel per frame at ambient air
%   shf_n ; if the sCMOS map is to shuffle, this is the input for shuffled
%   element idx
%% Initial Parameters and mem allocation:
if ~isfield(Optic, 'st_sbr')
    Optic.st_sbr = 0;
end
if ~isfield(Optic, 'off_fluo')
    Optic.off_fluo = 0;
end
if ~isfield(Cam, 'shf_n')
    Cam.shf_n = 0;
end

frames=size(blink_clean,3);
grid_fct = round(Grid.pxnum/Optic.downfactor); % create new blank grid for downsampling
% mem allocation
blinkpsf_clean = zeros ([grid_fct, grid_fct, frames]);
blinkpsf_noisy = zeros ([grid_fct, grid_fct, frames]);
data_bg = zeros (size(blink_clean));
num_loop = ceil(frames/subseq);
%% PSF creation
%% if Gaussian
% Generating PSF based on width[px] % sigma_px = fwhm_px/(2.335);
fwhm_px = Optic.fwhm_psf/Grid.pxsize; % on focal plane
y = generate_psf(fwhm_px); % use default kernel size, % big enough to provide circular psf affect
otf = psf2otf(y,[Grid.pxnum, Grid.pxnum]);

fwhm_out_list = Optic.fwhm_out;
otfout_list = cell(size(fwhm_out_list));
for fwn = 1: numel(fwhm_out_list)
    fwhm_out = fwhm_out_list(fwn);
    fwhmout_px = fwhm_out/Grid.pxsize; % out of focus plane
    yout = generate_psf(fwhmout_px, min(floor(Grid.pxnum/2)-2)); % as the fwhm is too big, default kernel is also big, max size can be the grid size% sigmaout_px = fwhmout_px/(2.335);
    otfout = psf2otf(yout,[Grid.pxnum, Grid.pxnum]);
    otfout_list{fwn} = otfout;  
end
%% if Custom (TO DO fro experimental PSF)
%% BG parameters
mean_signal = mean(nonzeros(blink_clean(:))); % mean signal from the pattern area (do not include the background)
%max_bg = (mean_signal/Optic.sbr/fwhm_px)/2; % calculate the max bg value using the user-defined ratio
% Out-of-focus light, selection of past-time frame and convolution
% if background is stationary, the structure is same for the all frames
% if not stationary, changes over the time, showing the SAME
% time-trace of of focal plane -  so correlates in time
% shifting and scaling are used to create a correlated but not-same
% pattern
if Optic.bgstationary
    out_frame =(circshift(blink_clean(:,:,ceil(end/2)),ceil([0.8 0.8].*Grid.pxnum*2)));
    out_frame = out_frame./mean(nonzeros(out_frame(:)));
    out_frame = out_frame';
    out_frame(out_frame<0) = 0 ;
    data_bg = repmat(out_frame,[1 1 frames]);
    out_frame = [];
else
    %(:,:,randperm(frames))
    data_bg =(0.05.*circshift(blink_clean,ceil([0.5 0.5].*Grid.pxnum*2))) + 0.5.*(circshift(blink_clean,ceil([0.4 0.4].*Grid.pxnum*2)))+ 0.5.*(circshift(blink_clean,ceil([0.1 0.1].*Grid.pxnum*2)));
    data_bg = data_bg./mean(nonzeros(data_bg(:)));
    data_bg (data_bg<0) = 0  ;
end

data_bg_rnd = zeros (size(blink_clean));
otf_rnd = 0;

if Optic.rand_bg
    data_bg_rnd = zeros (size(blink_clean));
    xpos = randi([1 Grid.pxnum], [Optic.rand_bg.*frames, 1]);
    ypos = randi([1 Grid.pxnum], [Optic.rand_bg.*frames, 1]);
    frpos = randi([1 frames], [Optic.rand_bg.*frames, 1]);
    subscripts_clean = sub2ind(size(data_bg_rnd), xpos, ypos, frpos);
    data_bg_rnd(subscripts_clean) = 1;
    fwhm_rnd = randi(Optic.rand_fwhm, 1)/Grid.pxsize;
    y_rnd = generate_psf(fwhm_rnd); % use default kernel size, % big enough to provide circular psf affect
    otf_rnd = psf2otf(y_rnd,[Grid.pxnum, Grid.pxnum]);

end

% USE A LOOP TO CREATE FINAL IMAGES TO FIT IN GPU MEMORY
% TODO automotize the #loops needed after checking the available gpu memory
for nf = 1:num_loop
    strt = 1 + (nf-1)*subseq;
    fnsh = min(strt + subseq - 1, frames);
    data_bg_tmp = data_bg(:,:,strt:fnsh);
    data_bg_rnd_tmp = data_bg_rnd(:,:,strt:fnsh);
    blink_clean_tmp = blink_clean(:,:,strt:fnsh);
    if useGPU 
        data_bg_tmp = gpuArray(data_bg_tmp);
        blink_clean_tmp = gpuArray(blink_clean_tmp);
        data_bg_rnd_tmp = gpuArray(data_bg_rnd_tmp);
        blpsf_tmp = real(gather(ifft2(fft2(blink_clean_tmp).*otf))); %convolve with psf on focal plane
        bgpsf_tmp = zeros(size(blpsf_tmp));

        for otn = 1: numel(otfout_list)
            bgpsf_tmp = bgpsf_tmp + real(gather(ifft2(fft2(data_bg_tmp).*otfout_list{otn}))); %convolve with out-of-focus PSF
        end

        bgpsf_tmp = bgpsf_tmp + real(gather(ifft2(fft2(data_bg_rnd_tmp).*otf_rnd)));
    else
        blpsf_tmp = real((ifft2(fft2(blink_clean_tmp).*otf)));
        bgpsf_tmp = zeros(size(blpsf_tmp));
        for otn = 1: numel(otfout_list)
            bgpsf_tmp = bgpsf_tmp + real((ifft2(fft2(data_bg_tmp).*otfout_list{otn})));
        end
         bgpsf_tmp = bgpsf_tmp + real((ifft2(fft2(data_bg_rnd_tmp).*otf_rnd)));

    end
    blpsf_tmp (blpsf_tmp < 0) = 0;
    bgpsf_tmp (bgpsf_tmp < 0) = 0;
    %% test
%     aa = downSample (blpsf_tmp, Optic.downfactor, useGPU);
%     figure
%     histogram(aa(aa>mean(aa,'all').*0.5));
%     bb = downSample (bgpsf_tmp, Optic.downfactor, useGPU);
%     figure
%     histogram(bb(bb>mean(bb,'all').*0.5));
    %%
    max_bg = mean(blpsf_tmp(blpsf_tmp>0),'all')./Optic.sbr;
    if Optic.st_sbr
        st_bg = mean(blpsf_tmp(blpsf_tmp>0),'all')./Optic.st_sbr;
    else
        st_bg = 0;
    end
    bgpsf_tmp = st_bg + max_bg.*bgpsf_tmp./mean(bgpsf_tmp(bgpsf_tmp>0),'all'); % rescale BG using weighting factor
    blinkpsf_clean(:,:,strt:fnsh) = downSample (blpsf_tmp, Optic.downfactor, useGPU);
    blinkpsf_noisy(:,:,strt:fnsh) = downSample (blpsf_tmp+ bgpsf_tmp, Optic.downfactor, useGPU); 

    clear bgpsf_tmp; %release memory
    clear blpsf_tmp;

    if strcmp(Cam.type, 'sCMOS')
        load([Cam.map filesep 'Gain.mat']); %gainmap
        load([Cam.map filesep 'Offset.mat']); %offsetmap
        load([Cam.map filesep 'Variance.mat']); %varmap
    
    
        if Cam.shf_n % if there is a data for how to shuffle the cam model, shuffle 
            gainmap = reshape(gainmap(Cam.shf_n), size(gainmap));
            offsetmap = reshape(offsetmap(Cam.shf_n), size(offsetmap));
            varmap = reshape(varmap(Cam.shf_n), size(varmap));
        end
        % gainmap has a different size than the simulatios; define the start
        % and final pixels in the map
        st_x = floor((size(gainmap,1) - grid_fct)/2);
        fn_x = st_x + grid_fct -1 ;
        st_y = floor((size(gainmap,2) - grid_fct)/2);
        fn_y = st_y + grid_fct -1 ;
        data_poisson_tmp = double(imnoise(uint16(blinkpsf_noisy(:,:,strt:fnsh).*gainmap(st_x:fn_x,st_y:fn_y)),'poisson'));
        blinkpsf_noisy(:,:,strt:fnsh) = data_poisson_tmp + randn(size(data_poisson_tmp)).*sqrt(varmap(st_x:fn_x,st_y:fn_y)) + offsetmap(st_x:fn_x,st_y:fn_y);

    elseif strcmp(Cam.type, 'EMCCD')
    elseif strcmp(Cam.type, 'Sim')
        % Simplified camera: flat Poisson shot noise + Gaussian readout noise
        data_poisson_tmp = double(imnoise(uint16(blinkpsf_noisy(:,:,strt:fnsh) .* Cam.Qgain), 'poisson'));
        blinkpsf_noisy(:,:,strt:fnsh) = data_poisson_tmp + randn(size(data_poisson_tmp)) .* Cam.readout;
    else
    end


end


if useGPU
    gpuDevice(1);
end

end

