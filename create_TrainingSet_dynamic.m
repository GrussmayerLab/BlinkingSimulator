%% create_TrainingSet_dynamic.m
% Generate a training set with DYNAMIC (moving) microtubules.
% Copy of create_TrainingSet.m using microtubules_dynamic pattern + OU shape fluctuations.
% Each FOV produces:
%   - GT/  — ground truth images (based on frame-1 emitter map)
%   - Noisy/00_mt_lines_mct.tif  — PSF-convolved MT contour movie (clean movement)
%   - Noisy/01_noisyvid_mct.tif  — HighSNR blinking movie
%   - Noisy/02..N_noisyvid_mct.tif — Low/random SNR variants

basesettings_path = 'Settings/BaseSettings_dynamic.m';
run(basesettings_path);

settings.seed     = randi([1, 10000]);
settings.mainpath = 'TrainingSet/tiff_files/Dynamic_Dens1000_on3_off2';
mkdir(settings.mainpath);

exp_time          = 1000 / Cam.fps;
settings.ontime       = 1 * exp_time;          % on-time: 10 ms at 100 fps
settings.offtime_list = [600, 1200, 2400];     % three off-times → three emitter densities
settings.avg_bleach   = 500;

settings.dens          = [5000, 5000];          % emitter density (#emitters/um^2) per pattern
settings.pattern_range = [20 100];              % number of MTs per FOV

settings.sbr_range    = [15 15 15];             % signal-to-background ratio (fixed at 15)
settings.stsbr_range  = [10 10 30];
settings.Ion_list     = [100, 80, 60, 40];      % 4 SNR levels per off-time
settings.fwhmout_range = [2000 4000 3000];

settings.num_movie = 50;
settings.num_snr   = 12;  % 3 off-times × 4 Ion values
settings.num_bg    = 0;
settings.rand_bg   = [0 1000];
settings.rand_fwhm = [300 500];
settings.rectime   = [1 1];   % [HighSNR, others] recording time in seconds

subseq = 50;
useGPU = 1;

settings.subfold_name = 'Training_';
settings.subext       = '_mct';

multiPatternExp_dynamic(basesettings_path, settings, subseq, useGPU);
