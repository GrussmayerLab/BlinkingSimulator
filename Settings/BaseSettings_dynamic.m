%% Variable declaration — Dynamic MT version
% Copy of BaseSettings_MISRGRU.m adapted for microtubules_dynamic.
% Pattern.Dyn controls OU shape fluctuations (physically realistic MT movement).

%%%%%%%%%%%%%%% FOV and PATTERN parameters %%%%%%%%%%%%%%%
Grid.pxsize =  10;      % Pixel size in nm (scalar)
Grid.pxnum = 1280;      % Pixel count on axis (integer)

Pattern.shape = {"microtubules_dynamic", "microtubules_dynamic"};

Pattern.rmax = 1;     % Outer radius in pixels / tube diameter
Pattern.rmin = 0.6*Pattern.rmax;

% OU dynamics parameters — controls MT shape fluctuations
Pattern.Dyn.sigma_angle = 0.8;   % rad — equilibrium bend amplitude per segment
Pattern.Dyn.L_corr      = 1;     % segments — spatial smoothness of bending
Pattern.Dyn.drift_D     = 0.000000;      % um^2/s — whole-MT lateral drift (0 = disabled)
Pattern.Dyn.cosa        = 0.05;
Pattern.Dyn.tau_relax   = 20;   % s — OU relaxation time (slow coherent movement)
% Pattern.Dyn.fps and Pattern.rectime are set per-movie in multiPatternExp_dynamic

%%%%%%%%%%%%%%% CAM parameters %%%%%%%%%%%%%%%

Cam.fps = 100;         % Acquisition rate of camera in frames/s (scalar)
Cam.type = 'Sim';      % No sCMOS map required
% EMCCD settings are not used in this version
Cam.gain = 4;          % # of electrons per photons absorbed by the CCD camera
Cam.readout = 1.6;     % root mean square readout noise
Cam.dark_current = 0.06;       % # of electrons per pixel per s at ambient air (+20°C)
Cam.thermal = Cam.dark_current/Cam.fps;
Cam.QE = 0.7;          % QE at 600nm
Cam.Qgain = Cam.QE * Cam.gain;

%%%%%%%%%%%%%%% FLUO EMITTER parameters %%%%%%%%%%%%%%%
% (set via settings struct in create_TrainingSet_dynamic.m)

%%%%%%%%%%%%%%% OPTICS parameters %%%%%%%%%%%%%%%

Optic.fwhm_gt = 55;     % FWHM of ground-truth PSF in nm
Optic.downfactor = 10;  % Downscaling factor (integer)
Optic.fwhm_psf = 270;   % FWHM of optics PSF in nm
Optic.bgstationary = 0;

%%%%%%%%%%%%%%% GT parameters %%%%%%%%%%%%%%%
GroundT.downfactor = Optic.downfactor;
GroundT.upfactor = [1 2];
GroundT.fwhm = (Optic.fwhm_psf)./(GroundT.upfactor);
