%%  This is function to simulate multiple experiments with same underlying pattern and blinking
% it will create one folder for each patter (_Training)
% with subfolders of Noisy, GT, MatlabSettings
% each Noisy folder will include blinking movies of the same pattern with
% different SNR and SBR settings
% the first movie will have the highest SNR


function [Optic, Cam, GroundT, Grid, Param, Pattern, Fluo] = multiPatternExp(basesettings_path, settings, subseq, useGPU)

run(basesettings_path);

% Optional grid/optic overrides from calling script (e.g. one_sample.m)
if isfield(settings, 'pxnum'),      Grid.pxnum = settings.pxnum;                                           end
if isfield(settings, 'downfactor'), Optic.downfactor = settings.downfactor; GroundT.downfactor = settings.downfactor; end

% extract the varying settings from the input
GroundT.seed = settings.seed;
GroundT.seed_origin =  settings.seed;
rng(GroundT.seed); % to create different patterns and to be able to create the same pattern later, save the seed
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
plotfig = 0 ;
Optic.rand_fwhm = settings.rand_fwhm;


%% start the loop for different subfolders -- same settings/ different patters -- noise and BG varies in each image

for pn = 1:num_movie

    GroundT.seed = randi([1 10000]) + pn;
    rng(GroundT.seed);


    
    subpath = [mainpath, filesep, sprintf('%03d', pn), '_', settings.subfold_name];
    mkdir(subpath)
     
    GTpath = [subpath filesep 'GT'];
    mkdir(GTpath);
    
    subpath_noisy = [subpath filesep 'Noisy'];
    mkdir(subpath_noisy)

    subpath_settings = [subpath filesep 'MatlabSettings'];
    mkdir(subpath_settings);
    
    % generate the GT - emitter distribution, and the blinking
    Pattern_tmp = Pattern;
    Param.pos = [];
    Param.emitternum = 0;
    Fluo_tmp = Fluo;
    for psn = 1: numel(Pattern.shape)
        % for each subfolder use a different # of patterns in the FOV
        Pattern_tmp.num = randi([pattern_range(1), pattern_range(2)]);
        Pattern_tmp.shape = Pattern.shape{psn};
        Fluo_tmp.dens = Fluo.dens(psn);
        if psn ==1
            [emitter_dist, ~ , Param] = dataGen(Grid, Fluo_tmp, Pattern_tmp, plotfig);
        else
            [emitter_dist_tmp, ~ , Param_tmp] = dataGen(Grid, Fluo_tmp, Pattern_tmp, plotfig);
            Param.pos = [Param.pos; Param_tmp.pos];
            Param.emitternum = Param.emitternum + Param_tmp.emitternum;
            emitter_dist = emitter_dist + emitter_dist_tmp;
            if isfield(Param_tmp, 'mask')
                if isfield(Param, 'mask')
                    Param.mask = Param.mask | Param_tmp.mask;
                else
                    Param.mask = Param_tmp.mask;
                end
            end
        end

    end
    Param.pxnum  = Grid.pxnum;
    Param.pxsize = Grid.pxsize;
    gtGen_v2(emitter_dist, GroundT, Param, GTpath, settings.subfold_name, plotfig, useGPU);

    % define different SNR and SBR for the same pattern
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
    %fwhmout_list = [fwhmout_range(3), fwhmout_range(1) + (fwhmout_range(2) - fwhmout_range(1)).*rand(1, num_snr)];
    fwhmout_list_list = cell(1,numel(Ion_list));
    for ssnr = 1:numel(Ion_list)
        % 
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
        if isfield(settings, 'shuf_noise'), Cam.shf_n = settings.shuf_noise; end
        Fluo.Ion     = Ion_list(ssnr);
        Fluo.offtime = movie_offtime(ssnr);
        Optic.sbr = sbr_list(ssnr);
        Optic.st_sbr = stsbr_list(ssnr);
        Optic.fwhm_out = fwhmout_list;
        Cam.rectime = settings.rectime((ssnr > 1) + 1 );
        % rng(GroundT.seed_origin);
        [blink_clean, Param] = blinkPSF(Grid, Cam, Fluo, Optic, Param);
        [~, blinkvid] = bgGen_Cam_v2(blink_clean, Cam, Grid, Optic, subseq, useGPU);
        name_noisy = strcat(subpath_noisy, filesep, sprintf('%02d',ssnr),'_noisyvid_', settings.subext);
        imwritestack(blinkvid,[name_noisy,'.tif']);

        %% Save MT line image alongside the HighSNR movie (ssnr==1)
        if ssnr == 1 && isfield(Param, 'mask')
            fwhm_px      = Optic.fwhm_psf / Grid.pxsize;
            otf_lines    = psf2otf(generate_psf(fwhm_px), [Grid.pxnum Grid.pxnum]);
            mt_lines     = real(ifft2(fft2(double(Param.mask)) .* otf_lines));
            mt_lines_down   = downSample(max(mt_lines, 0), Optic.downfactor, useGPU);
            mt_lines_uint16 = uint16(mt_lines_down ./ (max(mt_lines_down(:)) + eps) * 65535);
            name_lines = strcat(subpath_noisy, filesep, '00_mt_lines_', settings.subext);
            imwritestack(mt_lines_uint16, [name_lines '.tif']);
        end

    end
    Optic.fwhmout_list_list = fwhmout_list_list;

    % save the settings of each subfolder of different pattern
    Fluo.Ion_list = Ion_list;
    Optic.sbr_list = sbr_list;
    Optic.stsbr_list = stsbr_list;
    Optic.fwhmout_list = fwhmout_list;
    Cam.rectime_list = settings.rectime;
    name_tmp = strcat(subpath_settings, filesep, sprintf('%03d', pn), '_settings_','.mat');
    save(name_tmp,'Optic','Cam','GroundT','Grid','Param','Pattern','Fluo');

end