%% This is an example script for creating a training set for RESURF (or any other AI method)
% In this script, user defines the range of different input parameters
% Settings/BaseSettings_MISRGRU.m includes other default parameters (basesettings_path)

% Inputs:
%   seed: seed for the random generator
%   mainpath: folder path for the generated data
%   exp_time:       exposure time of the acquisition in ms
%   ontime:         average on-time of the blinking in ms
%   offtime:        average off-time of the blinking in ms
%   dens:           an array emitter densities (#emitters/um2) of each shape
%                   defined in base settings
%   pattern_range:  a range to randomly decide the number of patterns for each movie

%   parameters with a range to create random levels between min and max,
%   and one level for High SNR movie [min max HighSNR_level]:
%   sbr_range:      signal-to-background ratio for non-stationary(blinking) background 
%   stsbr_range:    signal-to-background ratio for stationary(non-blinking) background(offset) 
%   Ion_range:      average #photons/frame/emitter
%   fwhmout_range:  fwhm of non-stationary background
%   avg_bleach:     averaged bleaching time in seconds


%   num_movie:      number of micoscopy movies(acquisitions)-different FOVs
%   num_snr:        number of SNR and SBR settings for each FOV-(sub movies)
%   num_bg:         number of backgrounds with different FWHM,in range of:fwhmout_range
%   rand_bg:        number of random emitters in the background: [HighSNR_level, others]
%   rand_fwhm:      range to decide randomly for the FWHM of random emitters
%   rectime:        recording time in seconds (rectime*frame rate is the #frames)

%   subseq:         subsequent length is a workaround for memory problem,
%   each subseg (#frames) of movie is created and patched together later
%   useGPU:         is the system has a GPU:1, otherwise 0
%   shuf_noise:     the sCMOS camera map is shuffled for each experiment to change the place
%   of hot pixels

%   subfold_name:   key name of the each subfolder for each FOV "Training"-(001_Training, 002_Training, ...)
%   subext:         extension of letters at the end of the tiff file names
%   "_mct"
%   (01_noisyvid_mct.tif)




% The script will call multiPatternExp.m and result in a folder structure similar to followings:
  % Training_dataset
    %01_Dens1000_On3_Off2
        %001_Training
            %Noisy (Noisy tiff files)
                %01_noisy_mct.tif (High SNR movie)
                %02_noisy_mct.tif
                %...
                %11_noisy_mct.tif
            %GT (corresponding GT images for different orders of SOFI)
            %MatlabSettings
        %002_Training
        %...

%% Main Script for creating training set of RESURF

basesettings_path = 'Settings/BaseSettings_DNAorigami.m'; %% settings combinations
run(basesettings_path)
settings.seed = randi([1,10000]);
settings.mainpath = '/media/KG_miy/Blinking_Origami/TestingSet/tiff_files/3_DNAorigami80nm_on10_off200';
mkdir(settings.mainpath);
exp_time = 1000/Cam.fps; % exposure time in ms
settings.ontime = 10*exp_time; % on-time in frames*exp_time
settings.offtime = 200*exp_time; %off-time in frames*exp_time
settings.avg_bleach = 50;


settings.dens = [1000]; % Set an emitter density (#emitters/um^2) for each pattern
settings.pattern_range = [Pattern.num, Pattern.num]; % Set a number for each pattern type for each FOV 


% creates HSR_level for the first movie and creates other movies by using
% a random value between min_lim and max_lim.... [min_lim max_lim HSNR_level]
settings.sbr_range = [100 100 100]; % signal-to-background ratio for non-stationary(blinking) background 
settings.stsbr_range = [0.1 0.5 1];  % signal-to-background ratio for stationary(non-blinking) background
settings.Ion_range = [20 100 200];  % average #photons/frame/emitter
settings.fwhmout_range = [4000 4000 4000]; %FWHM of non-stationary background


settings.num_movie = 1;
settings.num_snr = 5; %10; % minimum 5
settings.num_bg = 0;
settings.rand_bg = [0 1000]; %[0 1000];
settings.rand_fwhm = [300 500];%[300 500];
settings.rectime = [1 1];
settings.save_cleanvid = 1;
settings.cleanBG = 1; % if include the BG in the clean video
settings.num_pattern = 1;

subseq = 50;
useGPU = 1;

load([Cam.map filesep 'Gain.mat']); %gainmap
settings.shuf_noise = randperm(numel(gainmap));
settings.subfold_name = 'Training_';
settings.subext = '_mct';
multiPatternExp(basesettings_path, settings, subseq, useGPU);