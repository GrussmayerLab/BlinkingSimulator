%%  Generate multiple FOV experiments with DYNAMIC (moving) microtubules.
% Copy of multiPatternExp.m adapted for microtubules_dynamic pattern.
% Each FOV gets:
%   - GT from the frame-1 emitter distribution
%   - 00_mt_lines_*.tif: PSF-convolved MT contour movie (deterministic movement)
%   - 01..N_noisyvid_*.tif: blinking movies at different SNR/SBR conditions

function [Optic, Cam, GroundT, Grid, Param, Pattern, Fluo] = multiPatternExp_dynamic(basesettings_path, settings, subseq, useGPU)

run(basesettings_path);

% Optional grid/optic overrides from calling script (e.g. one_sample_dynamic.m)
if isfield(settings, 'pxnum'),      Grid.pxnum = settings.pxnum;                                           end
if isfield(settings, 'downfactor'), Optic.downfactor = settings.downfactor; GroundT.downfactor = settings.downfactor; end

% extract the varying settings from the input
GroundT.seed = settings.seed;
GroundT.seed_origin = settings.seed;
rng(GroundT.seed);
mainpath = settings.mainpath;
Fluo.ontime = settings.ontime;
if isfield(settings, 'offtime'), Fluo.offtime = settings.offtime; end
Fluo.dens = settings.dens;
Fluo.avbleach = settings.avg_bleach;
sbr_range = settings.sbr_range;
stsbr_range = settings.stsbr_range;
if isfield(settings, 'Ion_range'), Ion_range = settings.Ion_range; end
fwhmout_range = settings.fwhmout_range;
pattern_range = settings.pattern_range;
num_snr = settings.num_snr;
num_bg = settings.num_bg;
num_movie = settings.num_movie;
plotfig = 0;
Optic.rand_fwhm = settings.rand_fwhm;

%% Loop over FOVs
for pn = 1:num_movie

    GroundT.seed = randi([1 10000]) + pn;
    rng(GroundT.seed);

    subpath          = [mainpath, filesep, sprintf('%03d', pn), '_', settings.subfold_name];
    GTpath           = [subpath filesep 'GT'];
    subpath_noisy    = [subpath filesep 'Noisy'];
    subpath_settings = [subpath filesep 'MatlabSettings'];
    mkdir(subpath); mkdir(GTpath); mkdir(subpath_noisy); mkdir(subpath_settings);

    %% Generate emitter distribution — merge two dynamic MT layers
    Pattern_tmp      = Pattern;
    Param.pos        = [];
    Param.emitternum = 0;
    Fluo_tmp         = Fluo;

    % Use the first rectime setting for geometry generation
    Cam.rectime = settings.rectime(1);

    for psn = 1:numel(Pattern.shape)
        Pattern_tmp.num        = randi([pattern_range(1), pattern_range(2)]);
        Pattern_tmp.shape      = Pattern.shape{psn};
        Pattern_tmp.Dyn        = Pattern.Dyn;
        Pattern_tmp.Dyn.fps    = Cam.fps;
        Pattern_tmp.rectime    = Cam.rectime;
        Fluo_tmp.dens          = Fluo.dens(psn);

        if psn == 1
            [emitter_dist, ~, Param] = dataGen(Grid, Fluo_tmp, Pattern_tmp, plotfig);
        else
            [emitter_dist_tmp, ~, Param_tmp] = dataGen(Grid, Fluo_tmp, Pattern_tmp, plotfig);
            Param.pos        = [Param.pos; Param_tmp.pos];
            Param.emitternum = Param.emitternum + Param_tmp.emitternum;
            emitter_dist     = emitter_dist + emitter_dist_tmp;
            if isfield(Param, 'pos_perframe')
                Param.pos_perframe = cat(1, Param.pos_perframe, Param_tmp.pos_perframe);
                Param.masks_stack  = Param.masks_stack | Param_tmp.masks_stack;
            end
        end
    end
    Param.pxnum  = Grid.pxnum;
    Param.pxsize = Grid.pxsize;

    %% Ground truth (frame-1 emitter map)
    gtGen_v2(emitter_dist, GroundT, Param, GTpath, settings.subfold_name, plotfig, useGPU);

    %% SNR/SBR variants
    if isfield(settings, 'Ion_list') && isfield(settings, 'offtime_list')
        % Paper: structured grid — 3 off-times × 4 Ion values = 12 movies
        movie_offtime = repelem(settings.offtime_list(:)', numel(settings.Ion_list));
        Ion_list      = repmat(settings.Ion_list(:)', 1, numel(settings.offtime_list));
        sbr_list      = sbr_range(3) * ones(1, numel(Ion_list));
        stsbr_list    = stsbr_range(3) * ones(1, numel(Ion_list));
    else
        % Legacy: random variation around given ranges
        Ion_list   = [Ion_range(3), Ion_range(3), Ion_range(1), Ion_range(1), Ion_range(1) + (Ion_range(2) - Ion_range(1)).*rand(1, max(0, num_snr - 3))];
        sbr_list   = [sbr_range(3), sbr_range(1), sbr_range(3), sbr_range(1), sbr_range(1) + (sbr_range(2) - sbr_range(1)).*rand(1, max(0, num_snr - 3))];
        stsbr_list = [stsbr_range(3), stsbr_range(1) + (stsbr_range(2) - stsbr_range(1)).*rand(1, numel(Ion_list) - 1)];
        movie_offtime = repmat(Fluo.offtime, 1, numel(Ion_list));
    end
    fwhmout_list_list = cell(1, numel(Ion_list));

    for ssnr = 1:numel(Ion_list)
        if ssnr == 1
            fwhmout_list = fwhmout_range(3);
        elseif ssnr == 2
            fwhmout_list = [fwhmout_range(1), fwhmout_range(3)];
        elseif ssnr == 3
            fwhmout_list = fwhmout_range(3);
        elseif ssnr == 4
            fwhmout_list = [fwhmout_range(1), fwhmout_range(3)];
        else
            fwhmout_list = [fwhmout_range(1), fwhmout_range(1) + (fwhmout_range(2) - fwhmout_range(1)).*rand(1, num_bg), fwhmout_range(3)];
        end
        fwhmout_list_list{ssnr} = fwhmout_list;

        if ssnr == 1
            Optic.rand_bg = settings.rand_bg(1);
        else
            Optic.rand_bg = settings.rand_bg(2);
        end
        if isfield(settings, 'shuf_noise')
            Cam.shf_n = settings.shuf_noise;
        end

        Fluo.Ion     = Ion_list(ssnr);
        Fluo.offtime = movie_offtime(ssnr);
        Optic.sbr    = sbr_list(ssnr);
        Optic.st_sbr = stsbr_list(ssnr);
        Optic.fwhm_out = fwhmout_list;
        Cam.rectime  = settings.rectime((ssnr > 1) + 1);

        [blink_clean, Param] = blinkPSF(Grid, Cam, Fluo, Optic, Param);
        [~, blinkvid]        = bgGen_Cam_v2(blink_clean, Cam, Grid, Optic, subseq, useGPU);
        name_noisy = strcat(subpath_noisy, filesep, sprintf('%02d', ssnr), '_noisyvid_', settings.subext);
        imwritestack(blinkvid, [name_noisy '.tif']);

        %% Save MT line movie alongside the HighSNR movie (ssnr==1)
        if ssnr == 1 && isfield(Param, 'masks_stack')
            fwhm_px      = Optic.fwhm_psf / Grid.pxsize;
            otf_lines    = psf2otf(generate_psf(fwhm_px), [Grid.pxnum Grid.pxnum]);
            nframes      = size(Param.masks_stack, 3);
            mt_lines     = zeros(Grid.pxnum, Grid.pxnum, nframes);
            for f = 1:nframes
                mt_lines(:,:,f) = real(ifft2(fft2(double(Param.masks_stack(:,:,f))) .* otf_lines));
            end
            mt_lines_down   = downSample(max(mt_lines, 0), Optic.downfactor, useGPU);
            mt_lines_uint16 = uint16(mt_lines_down ./ (max(mt_lines_down(:)) + eps) * 65535);
            name_lines = strcat(subpath_noisy, filesep, '00_mt_lines_', settings.subext);
            imwritestack(mt_lines_uint16, [name_lines '.tif']);
        end

    end
    Optic.fwhmout_list_list = fwhmout_list_list;

    % Save settings
    Fluo.Ion_list    = Ion_list;
    Optic.sbr_list   = sbr_list;
    Optic.stsbr_list = stsbr_list;
    Optic.fwhmout_list = fwhmout_list;
    Cam.rectime_list = settings.rectime;
    name_tmp = strcat(subpath_settings, filesep, sprintf('%03d', pn), '_settings_', '.mat');
    save(name_tmp, 'Optic', 'Cam', 'GroundT', 'Grid', 'Param', 'Pattern', 'Fluo');

end
