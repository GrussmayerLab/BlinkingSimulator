%% one_sample_dynamic.m
% Preview one FOV with dynamic (moving) microtubules.
% Uses the same settings as create_TrainingSet_dynamic.m via BaseSettings_dynamic.m.

addpath(genpath('Utils'));
addpath(genpath('Utils/PatternGenerator'));
addpath(genpath('Utils/GroundTruth'));
addpath(genpath('Utils/helpers'));
addpath(genpath('Utils/io'));

basesettings_path = 'Settings/BaseSettings_dynamic.m';
run(basesettings_path);

%% Settings — identical to create_TrainingSet_dynamic.m
settings.seed          = 42;
settings.mainpath      = 'one_sample_dynamic_output';
settings.num_movie     = 1;
settings.num_snr       = 12;  % 3 off-times × 4 Ion values
settings.num_bg        = 0;
settings.subfold_name  = 'Training_';
settings.subext        = '_mct';
settings.pattern_range = [20 100];
settings.dens          = [5000, 5000];
settings.rectime       = [1 1];
settings.rand_bg       = [100 1000];
settings.rand_fwhm     = [300 500];
settings.sbr_range     = [15 15 15];
settings.stsbr_range   = [10 10 30];
settings.Ion_list      = [100, 80, 60, 40];
settings.offtime_list  = [600, 1200, 2400];
settings.fwhmout_range = [2000 4000 3000];

exp_time             = 1000 / Cam.fps;
settings.ontime      = 1 * exp_time;
settings.avg_bleach  = 500;

%% Grid overrides for preview (full pipeline uses 1280px)
settings.pxnum      = 2560;  % must be > 277px (GT PSF kernel size)
settings.downfactor = 10;     % 1024/4 = 256px output

mkdir(settings.mainpath);
subseq = 10; useGPU = 1;

[Optic, ~, GroundT, Grid, Param, ~, ~] = multiPatternExp_dynamic(basesettings_path, settings, subseq, useGPU);

%% Build per-frame emitter distribution and generate super-resolved GT movie
% Param.pos_perframe: [emitternum × frames × 2] — (y,x) per frame
if isfield(Param, 'pos_perframe')
    num_frames = size(Param.pos_perframe, 2);
    emitter_dist_movie = zeros(Grid.pxnum, Grid.pxnum, num_frames);
    for f = 1:num_frames
        py = Param.pos_perframe(:, f, 1);
        px = Param.pos_perframe(:, f, 2);
        emitter_dist_movie(:,:,f) = accumarray([py, px], 1, [Grid.pxnum, Grid.pxnum]);
    end

    % Use only the 2x super-resolved level (135 nm) for the movie GT
    GroundT_movie          = GroundT;
    GroundT_movie.upfactor = [2];
    GroundT_movie.fwhm     = [Optic.fwhm_psf / 2];  % 135 nm with default 270 nm PSF

    GTpath = [settings.mainpath filesep '001_Training_' filesep 'GT'];
    gtGen_movie(emitter_dist_movie, GroundT_movie, Param, GTpath, settings.subfold_name, 0, useGPU);
end

%% Visualise output
% noisypath = [settings.mainpath filesep '001_Training_' filesep 'Noisy'];
% figure('Name', 'Dynamic preview', 'Position', [50 50 1100 380]);
%
% subplot(1,3,1);
% img = imread([noisypath filesep '00_mt_lines__mct.tif']);
% imagesc(img); axis image off; colormap(gca, gray); title('MT lines — frame 1');
%
% subplot(1,3,2);
% img = imread([noisypath filesep '01_noisyvid__mct.tif']);
% imagesc(img); axis image off; colormap(gca, hot); title('High SNR — frame 1');
%
% subplot(1,3,3);
% img = imread([noisypath filesep '02_noisyvid__mct.tif']);
% imagesc(img); axis image off; colormap(gca, hot); title('Low SNR — frame 1');
%
% %% Play MT line movie
% mt_lines = loadData([noisypath filesep '00_mt_lines__mct.tif']);
% figure('Name', 'MT lines — moving structures');
% implay(double(mt_lines) ./ 65535);
%
% %% Play 2x super-resolved cumulant GT movie
% gt_cum_path = [settings.mainpath filesep '001_Training_' filesep 'GT' filesep ...
%     'ConvDown' filesep 'Rescaled_GTcum'];
% gt_cum_fwhm = Optic.fwhm_psf / 2;
% gt_cum_file = [gt_cum_path filesep '2o_cum_' settings.subfold_name '_GTconvres_' num2str(gt_cum_fwhm) 'nm.tif'];
% if exist(gt_cum_file, 'file')
%     gt_cum_movie = loadData(gt_cum_file);
%     figure('Name', '2o cum GT movie — super-resolved');
%     implay(double(gt_cum_movie) ./ 65535);
% end
