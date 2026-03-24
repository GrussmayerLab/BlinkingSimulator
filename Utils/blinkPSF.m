function [blink_clean, Param] = ...
    blinkPSF(Grid, Cam, Fluo, Optic, Params, plotfig, saveParam)
% Function that adds blinking to existing emitter locations and convolves
% with GT PSF
%
% Inputs:
% Grid          struct
%    pxsize     scalar, size of pixels [nm]
%    pxnum      integer, amount of pixels on axis
% Cam           struct
%    fps        integer, frames per second [1/s]
%    rectime    scalar, seconds of recording time [s]
% Fluo          struct
%    avbleach   scalar, average bleach time [s]
%    ontime     scalar, average ontime of emitter [ms]
%    offtime    scalar, average offtime of emitter [ms]
%    Ion        scalar, average signal/emitter/frame
% Optic         struct
%    fwhm_gt    scalar, FWHM of ground truth PSF [nm]
% plotfig       boolean, true to plot blinking video
% saveParam     boolean, true to save Param as Param.mat in current folder
%
% Outputs:
% blink_clean   double array, blinking data without PSF convolution,...
%               shape: [pxnum, pxnum, frames]
% blink_psf     double array, blinking data with GT PSF applied, shape: 
%               [pxnum, pxnum, frames]
% Param         struct
%    ontime     scalar, average ontime of emitter [ms]
%    offtime    scalar, average offtime of emitter [ms]
%    avbleach   scalar, average bleach time [s]
%    rectime    scalar, seconds of recording time [s]
%    fps        integer, frames per second [1/s]
%    Ion        scalar, average signal/emitter/frame
%    fwhm_gt    scalar, FWHM of ground truth PSF [nm]
%

if ~exist('plotblink', 'var')
    plotfig=false;
end
if ~exist('saveParam', 'var')
    saveParam=false;
end
if strcmp(class(Params), 'struct')
    Param = Params;
elseif strcmp(class(Params), 'cell') & numel(Params) > 1
    Param = Params{1}; %static element
    Param_dyn = Params{2}; % dynamic element
else
    error('Data type should be either a struct or a cell with more than one element')

end
%% Adding blinking using on-time probability function

frames = Cam.fps*Cam.rectime;
time_bl = Fluo.avbleach*Cam.fps;


emitter_brightness = zeros(Param.emitternum,frames);
blink_clean = zeros(Grid.pxnum,Grid.pxnum,frames);

% Precompute ontime and offtime factors
ontime_factor = Fluo.ontime * Cam.fps / 1000;
offtime_factor = Fluo.offtime * Cam.fps / 1000;

%calculate blinkings over time for each emitter
% Parallized loop for calculating brightness
parfor kk = 1:Param.emitternum
    emitter_brightness(kk,:) = brightness(Fluo.Ion, ontime_factor, offtime_factor, time_bl, frames);
end

if isfield(Param, 'pos_perframe')
    % Dynamic case: emitter positions change each frame
    for kk = 1:Param.emitternum
        for f = 1:frames
            py = Param.pos_perframe(kk, f, 1);
            px = Param.pos_perframe(kk, f, 2);
            if py >= 1 && py <= Grid.pxnum && px >= 1 && px <= Grid.pxnum
                blink_clean(py, px, f) = blink_clean(py, px, f) + emitter_brightness(kk, f);
            end
        end
    end
else
    % Static case: original behaviour
    for kk = 1:Param.emitternum
        blink_clean(Param.pos(kk, 2), Param.pos(kk, 1), :) = emitter_brightness(kk, :);
    end
end
clear emitter_brightness;

% If there is a dynamic part exist, oncorporate the movement
if exist('Param_dyn', 'var')

    if strcmp(Pattern.movement,'shift')
        parfor kk = 1:Param_dyn.emitternum
        emitter_brightness(kk,:) = brightness(Fluo.Ion, ontime_factor, offtime_factor, time_bl, frames);
        end
        shift_intime = repmat(Param_dyn.shift, [frames, 1]).*[[0:frames-1].', zeros(frames,1)]; % calculate the shift in time relative to starting positions (in px)- in this case only moves horizontally
        for kk = 1:Param_dyn.emitternum
            try
                ind1 = sub2ind(size(blink_clean),Param_dyn.pos(kk, 2) + shift_intime(:,2), Param_dyn.pos(kk, 1) + shift_intime(:,1), [1:frames].'); % find the linear index for that emitter in each frame in blink_clean
            catch
                 error('sth is wrong')
            end
            ind2 = sub2ind(size(emitter_brightness),repmat(kk,[1 frames]),[1:frames]); % find the corresponding linear index of the emitter in emitter_brightness matrix
            blink_clean(ind1) = emitter_brightness(ind2);
        end
    elseif strcmp(Pattern.movement, 'mito')
    end

end

% blink_clean = blink_clean./max(blink_clean,[],'all');

%% Convolution with GT PSF 
% Create PSF for ground truth
% y = generate_psf(Optic.fwhm_gt/Grid.pxsize);
% otf = psf2otf(y,[Grid.pxnum,Grid.pxnum]);
% %OTF cutoff
% blink_psf=zeros(Grid.pxnum,Grid.pxnum,frames);
% for k=1:frames
%     SIM = ifft2(fft2(blink_clean(:,:,k)).*otf);
%     SIM = real(SIM);
%     SIM(SIM < 0) = 0;
%     blink_psf(:,:,k)=SIM;
% end
%blink_psf =blink_psf./max(blink_psf,[],'all');

%% Plotting and saving data
if plotfig
    implay(blink_psf/max(blink_psf,[],'all'))

    % Below automatically fits video to window size
    set(0,'showHiddenHandles','on');
    fig_handle = gcf ;  
    fig_handle.findobj;
    ftw = fig_handle.findobj ('TooltipString', 'Maintain fit to window');    
    ftw.ClickedCallback();
end

% Saving used parameters to struct
Param.ontime=Fluo.ontime;
Param.offtime=Fluo.offtime;
Param.avbleach=Fluo.avbleach;
Param.rectime=Cam.rectime;
Param.fps=Cam.fps;
Param.Ion=Fluo.Ion;
%Param.fwhm_gt=Optic.fwhm_gt;

if saveParam
    save("Param.mat", "Param")
end

end