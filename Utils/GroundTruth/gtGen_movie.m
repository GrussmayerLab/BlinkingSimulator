function [gt_convolved] = gtGen_movie(emitter_dist, GroundT, Param, savepath, folname, plotfig, useGPU)

% Function that convolves the emitter distribution and apply the necessary
% down/upscaling to create ground truth noise free data
% downsamples the fine-grid to match the image in camera plane and
% upsamples to match GT fwhm, creates a movie of GT
% creates a GT folder including tiff files with a
% matching resolution to the fwhm_list; creates Rescaled_GT to match SOFI
% image size and Rescaled_GTcum to match SOFI raw cumulant resolution:
% sqrt(FWHM)

% Inputs:
% emitter_dist:  double array, emitter map, shape: [pxnum, pxnum]
% GroundT:       strcut with fields dowfactor, upfactor, fwhm
% --downfactor:  integer,magnification of the microscope or the downsampling
%   factor for the fine grid of emitter distribution
% --upfactor:    integer, list of magnifications to be used to create ground-truth
% Param:         strcut with the fields pxsize, pxnum
% --pxsize:      scalar, size of pixels [nm]
% --pxnum:       integer, amount of pixels on axis x,y
% savepath:      string, mainpath to create subfolders for different versions of
% the GT images
% folname:       string, keyword for naming the tiff files
% plotfig:       boolean, true: to create a matlab figure to plot the GT
% useGPU:        to create gpu arrays if GPU exists


%% Parameter check

if ~exist('plotfig', 'var')
    plotfig=false;
end
if ~exist('savepath', 'var')
    savepath=false;
end
fwhm_list = GroundT.fwhm;
downfactor = GroundT.downfactor;
upfactor_list = GroundT.upfactor;
pxsize = Param.pxsize;
pxnum = Param.pxnum;
savepath = [savepath filesep 'ConvDown'];
mkdir(savepath)
num_frames = size(emitter_dist, 3);
%accumulated_dataint = zeros((pxnum / 10), (pxnum / 10), num_frames);
%accumulated_dataint_soficum = zeros((pxnum / 10) - 3, (pxnum / 10) - 3, num_frames);

%% Loop over each frame of the movie
for fl = 1:numel(fwhm_list)
    %% For each FWHM values apply convolution on real sample - downsample onto camera - upsample to create final high resolution GT 
    fi = upfactor_list(fl);
    strt = min(fi,2);
    accumulated_dataint_sofi    = zeros(fi*((pxnum / GroundT.downfactor) - 3)-(fi - 1), fi*((pxnum / GroundT.downfactor)-3) - (fi -1), num_frames);
    accumulated_dataint_soficum = zeros(fi*((pxnum / GroundT.downfactor) - 3)-(fi - 1), fi*((pxnum / GroundT.downfactor)-3) - (fi -1), num_frames);
    for frame = 1:num_frames
        emitter_frame = emitter_dist(:, :, frame);

        psf_gt = fwhm_list(fl);
        y = generate_psf_imdecor(psf_gt/pxsize,2);
        ycum = generate_psf_imdecor(sqrt(2).*psf_gt/pxsize,2);
        otf = psf2otf(y,[pxnum,pxnum]);
        otfcum = psf2otf(ycum,[pxnum,pxnum]);
    
        SIM = ifft2(fft2(emitter_frame).*otf);
        SIM = real(SIM);
        SIM(SIM < 0) = 0; 
    
        SIMcum = ifft2(fft2(emitter_frame).*otfcum);
        SIMcum = real(SIMcum);
        SIMcum(SIMcum < 0) = 0; 
        %imwritestack((emitter_frame),[savepath,filesep,'emitterdist_' folname,'_.tif']);
    
        % Down sampling from real sample to camera image
    
        % make it more efficient
         SIM_down = downSample(SIM, downfactor, useGPU);
        SIM_down_cum=downSample(SIMcum, downfactor, useGPU);
        
        % normalize and rescale to fit SOFI results
        SIM_down = SIM_down./max(SIM_down(:));
        SIM_down_sofi = SIM_down(2:end-2,2:end-2);
        SIM_down_cum = SIM_down_cum./max(SIM_down_cum(:));
        SIM_down_soficum = SIM_down_cum(2:end-2,2:end-2);
        % upsampling and rescaling for higher resolution
        fi = upfactor_list(fl);
        dataint=fourierInterpolation(SIM_down,[fi,fi],'lateral');
        dataint(dataint<0)=0;
        dataint = 2^16.*dataint./(max(dataint(:)));
        strt = min(fi,2);
        dataint_sofi=fourierInterpolation(SIM_down_sofi,[fi,fi],'lateral');
        dataint_sofi = dataint_sofi(strt:end-(fi - strt),strt:end-(fi - strt));
        dataint_sofi(dataint_sofi<0)=0;
        dataint_sofi = 2^16.*dataint_sofi./(max(dataint_sofi(:)));
    
        dataint_soficum=fourierInterpolation(SIM_down_soficum,[fi,fi],'lateral');
        dataint_soficum = dataint_soficum(strt:end-(fi - strt),strt:end-(fi - strt));
        dataint_soficum(dataint_soficum<0)=0;
        dataint_soficum = 2^16.*dataint_soficum./(max(dataint_soficum(:)));
        accumulated_dataint_sofi(:, :, frame)    = dataint_sofi;
        accumulated_dataint_soficum(:, :, frame) = dataint_soficum;

        % upsampling and rescaling for higher resolution
        % dataint=downSample(SIM,ceil(downfactor/fi), useGPU);
        % dataint(dataint<0)=0;
        % dataint = 2^16.*dataint./(max(dataint(:)));
        % dataint_sofi=downSample(SIM(downfactor+1:end-2*downfactor,downfactor+1:end-2*downfactor),downfactor/fi, useGPU);
        % dataint_sofi = dataint_sofi(strt:end-(fi - strt),strt:end-(fi - strt));
        % dataint_sofi(dataint_sofi<0)=0;
        % dataint_sofi = 2^16.*dataint_sofi./(max(dataint_sofi(:)));
        % 
        % dataint_soficum=downSample(SIMcum(downfactor+1:end-2*downfactor,downfactor+1:end-2*downfactor),downfactor/fi, useGPU);
        % dataint_soficum = dataint_soficum(strt:end-(fi - strt),strt:end-(fi - strt));
        % dataint_soficum(dataint_soficum<0)=0;
        % dataint_soficum = 2^16.*dataint_soficum./(max(dataint_soficum(:)));

        % Store the ground truth data for each frame
        %accumulated_dataint(:, :, frame) = dataint;
        % if size(dataint_sofi, 1) == 249
        %     accumulated_dataint_sofi(:, :, frame) = dataint_sofi;
        % end
        %accumulated_dataint_soficum(:, :, frame) = dataint_soficum;
    end

    %% Save the accumulated ground truth data as a single TIFF file
    sofi_path = strcat(savepath, filesep, 'Rescaled_GT');
    mkdir(sofi_path)
    sofi_pathcum = strcat(savepath, filesep, 'Rescaled_GTcum');
    mkdir(sofi_pathcum)
    if savepath      
        %imwritestack((accumulated_dataint),[savepath,filesep,num2str(fi),'o_' folname,'_GTconv',num2str(psf_gt),'nm.tif']);
        imwritestack((accumulated_dataint_sofi),   [sofi_path,   filesep, num2str(fi), 'o_'     folname, '_GTconvres_',  num2str(psf_gt), 'nm.tif']);
        imwritestack((accumulated_dataint_soficum), [sofi_pathcum, filesep, num2str(fi), 'o_cum_' folname, '_GTconvres_', num2str(psf_gt), 'nm.tif']);
    end
end