%%  This is function to simulate multiple experiments with a same underlying pattern and blinking
% Only the noise and background level will change. The image sequence with
% the highest SNR will include 1000 frames to reconstruct common SOFI target and the rest will have 20 frames
% It will save the videos in 'Noisy' folder and deconvolved GT in 'GT' folder

function [Optic, Cam, GroundT, Grid, Param, Pattern, Fluo] = multiPatternExp(basesettings_path, settings, subseq, useGPU)

run(basesettings_path);

% extract the varying settings from the input
GroundT.seed = settings.seed;
GroundT.seed_origin =  settings.seed;
rng(GroundT.seed); % to create different patterns and to be able to create the same pattern later, save the seed
mainpath = settings.mainpath;
Fluo.ontime = settings.ontime;
Fluo.offtime = settings.offtime;
Fluo.dens = settings.dens;
Fluo.avbleach = settings.avg_bleach;
sbr_range = settings.sbr_range; % [min_rest max_rest HSNR_level ]
stsbr_range = settings.stsbr_range; % [min_rest max_rest HSNR_level ]
Ion_range = settings.Ion_range; % [min_rest max_rest HSNR_level ]
fwhmout_range = settings.fwhmout_range; % [min_rest max_rest HSNR_level ]
pattern_range = settings.pattern_range;
num_snr = settings.num_snr;
num_bg = settings.num_bg;
num_pattern = settings.num_pattern;
plotfig = 0 ;
Optic.rand_fwhm = settings.rand_fwhm;


%% start the loop for different subfolders -- same settings/ different patters -- noise and BG varies in each image

for pn = 1:num_pattern

    GroundT.seed = randi([1 10000]) + pn;
    rng(GroundT.seed);


    
    subpath = [mainpath, filesep, sprintf('%03d', pn), '_', settings.subfold_name];
    mkdir(subpath)
     
    GTpath = [subpath filesep 'GT'];
    mkdir(GTpath);
    
    subpath_noisy = [subpath filesep 'Noisy'];
    mkdir(subpath_noisy)

    if settings.save_cleanvid
        subpath_clean = [subpath filesep 'Clean'];
        mkdir(subpath_clean)
    end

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

        end

    end
    gtGen_v2(emitter_dist, GroundT, Param, GTpath, settings.subfold_name, plotfig, useGPU);
    gtGen_v4(emitter_dist, GroundT, Param, GTpath, settings.subfold_name, plotfig, useGPU);


    % define different SNR and SBR for the same pattern
    Ion_list = [Ion_range(3), Ion_range(3), Ion_range(1), Ion_range(1), Ion_range(1) + (Ion_range(2) - Ion_range(1)).*rand(1, num_snr - 3)];
    sbr_list = [sbr_range(3), sbr_range(1), sbr_range(3), sbr_range(1), sbr_range(1) + (sbr_range(2) - sbr_range(1)).*rand(1, num_snr - 3)];
    stsbr_list =  [stsbr_range(3), stsbr_range(1) + (stsbr_range(2) - stsbr_range(1)).*rand(1, num_snr)];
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
        Cam.shf_n = settings.shuf_noise;
        Cam.cleanBG = settings.cleanBG;
        Fluo.Ion = Ion_list(ssnr);
        Optic.sbr = sbr_list(ssnr);
        Optic.st_sbr = stsbr_list(ssnr);
        Optic.fwhm_out = fwhmout_list;
        Cam.rectime = settings.rectime((ssnr > 1) + 1 );
        % rng(GroundT.seed_origin);
        [blink_clean, Param] = blinkPSF(Grid, Cam, Fluo, Optic, Param);
        if settings.save_cleanvid
            [cleanvid, blinkvid] = bgGen_Cam_v2(blink_clean, Cam, Grid, Optic, subseq, useGPU);
            name_clean = strcat(subpath_clean, filesep, sprintf('%02d',ssnr),'_cleanvid_', settings.subext);
            parallelWriteTiff([name_clean,'.tif'], uint16(cleanvid));
            %imwritestack(cleanvid,[name_clean,'.tif']);
        else
            [~, blinkvid] = bgGen_Cam_v2(blink_clean, Cam, Grid, Optic, subseq, useGPU);
        end
        
        name_noisy = strcat(subpath_noisy, filesep, sprintf('%02d',ssnr),'_noisyvid_', settings.subext);
        parallelWriteTiff([name_noisy,'.tif'], uint16(blinkvid));
        %imwritestack(blinkvid,[name_noisy,'.tif']);
    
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