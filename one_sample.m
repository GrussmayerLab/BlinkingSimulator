%% one_sample.m
% Preview one FOV with static microtubules.
% Uses the same settings as create_TrainingSet.m via BaseSettings_static_sim.m.

addpath(genpath('Utils'));
addpath(genpath('Utils/PatternGenerator'));
addpath(genpath('Utils/GroundTruth'));
addpath(genpath('Utils/helpers'));
addpath(genpath('Utils/io'));

basesettings_path = 'Settings/BaseSettings_static_sim.m';
run(basesettings_path);

%% Settings — same parameters as create_TrainingSet.m
settings.seed          = 42;
settings.mainpath      = 'one_sample_output';
settings.num_movie     = 1;
settings.num_snr       = 2;
settings.num_bg        = 0;
settings.subfold_name  = 'Training_';
settings.subext        = '_mct';
settings.pattern_range = [5 15];
settings.dens          = [1000, 1000];
settings.rectime       = [1 1];
settings.rand_bg       = [0 1000];
settings.rand_fwhm     = [300 500];
settings.sbr_range     = [0.5 0.15 15];
settings.stsbr_range   = [10 10 30];
settings.Ion_range     = [20 100 200];
settings.fwhmout_range = [2000 4000 3000];

exp_time             = 1000 / Cam.fps;
settings.ontime      = 3 * exp_time;
settings.offtime     = 2 * exp_time;
settings.avg_bleach  = 50;

%% Grid overrides for preview (full pipeline uses 1280px)
settings.pxnum      = 512;   % must be > 277px (GT PSF kernel size)
settings.downfactor = 4;     % 512/4 = 128px output

mkdir(settings.mainpath);
subseq = 10; useGPU = 0;

multiPatternExp(basesettings_path, settings, subseq, useGPU);

%% Visualise output
noisypath = [settings.mainpath filesep '001_Training_' filesep 'Noisy'];
figure('Name', 'Static preview', 'Position', [50 50 800 380]);

subplot(1,2,1);
img = imread([noisypath filesep '01_noisyvid__mct.tif']);
imagesc(img); axis image off; colormap(gca, hot); title('High SNR — frame 1');

subplot(1,2,2);
img = imread([noisypath filesep '02_noisyvid__mct.tif']);
imagesc(img); axis image off; colormap(gca, hot); title('Low SNR — frame 1');
