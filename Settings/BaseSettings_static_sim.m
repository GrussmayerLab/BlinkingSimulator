%% Variable declaration — Static MT, Sim camera version
% Copy of BaseSettings_MISRGRU.m with Cam.type='Sim' (no sCMOS map required).
% Used by one_sample.m for single-FOV preview runs.

%%%%%%%%%%%%%%% FOV and PATTERN parameters %%%%%%%%%%%%%%%
Grid.pxsize =  10;      % Pixel size in nm (scalar)
Grid.pxnum = 2560;      % Pixel count on axis (integer)

Pattern.shape = {"microtubules","microtubules"};

Pattern.rmax = 1;
Pattern.rmin = 0.6*Pattern.rmax;

%%%%%%%%%%%%%%% CAM parameters %%%%%%%%%%%%%%%

Cam.fps = 100;
Cam.type = 'Sim';       % No sCMOS map required
Cam.gain = 4;
Cam.readout = 1.6;
Cam.dark_current = 0.06;
Cam.thermal = Cam.dark_current/Cam.fps;
Cam.QE = 0.7;
Cam.Qgain = Cam.QE * Cam.gain;

%%%%%%%%%%%%%%% OPTICS parameters %%%%%%%%%%%%%%%

Optic.fwhm_gt = 55;
Optic.downfactor = 10;
Optic.fwhm_psf = 220;
Optic.bgstationary = 0;

%%%%%%%%%%%%%%% GT parameters %%%%%%%%%%%%%%%
GroundT.downfactor = Optic.downfactor;
GroundT.upfactor = [1 2];
GroundT.fwhm = (Optic.fwhm_psf)./(GroundT.upfactor);
