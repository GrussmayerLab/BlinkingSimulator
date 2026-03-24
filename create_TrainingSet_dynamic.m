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
settings.ontime   = 3 * exp_time;
settings.offtime  = 2 * exp_time;
settings.avg_bleach = 50;

settings.dens          = [1000, 1000];
settings.pattern_range = [15 50];

% [min max HighSNR_level]
settings.sbr_range    = [0.5 0.15 15];
settings.stsbr_range  = [10 10 30];
settings.Ion_range    = [20 100 200];
settings.fwhmout_range = [2000 4000 3000];

settings.num_movie = 50;
settings.num_snr   = 10;
settings.num_bg    = 0;
settings.rand_bg   = [0 1000];
settings.rand_fwhm = [300 500];
settings.rectime   = [1 1];   % [HighSNR, others] recording time in seconds

subseq = 50;
useGPU = 1;

settings.subfold_name = 'Training_';
settings.subext       = '_mct';

multiPatternExp_dynamic(basesettings_path, settings, subseq, useGPU);
