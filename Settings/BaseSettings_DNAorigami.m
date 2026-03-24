%% Variable declaration

%%%%%%%%%%%%%%% FOV and PATTERN parameters %%%%%%%%%%%%%%%
Grid.pxsize =  10;      % Pixel size in nm (scalar)
Grid.pxnum = 1280;      % Pixel count on axis (integer)
Pattern.num = 50;
Pattern.shape = {"DNAorigami"}; %"mithocondria","mithocondria" "microtubules","microtubules" Pattern shape: circle, siemens, annular, random, segment...
%Pattern.num = randi([15, 100]); % it was between 30 and 100      % Frequency of pattern (integer), not used in random

% Generate random number between 0 and 1, scale, and shift to fit the
% desired range
Pattern.rmax = 24;     % Outer radius in pixels, used in circle...or lengths of filaments
% and annular, (num,1) scalar array
Pattern.rmin = 2;   % Inner radius in pixels, used in annular,... or width of filaments
% (num,1) scalar array
Pattern.center = randomly_distribute_centerpoints(Pattern.num, Grid.pxnum, Pattern.rmax); % Preferably, no overlap
Pattern.bindingSites = 3; %in pixels, parameter for DNAorigami emitters with equal spacing
% Positions of center pattern [xpos1 ypos1;] in pixels, used in circle,segments and annular: (num,2) scalar array
Pattern.theta  = rand(Pattern.num,2).*pi;
%[0, pi/4, pi/2, -pi/8, pi/5, -pi/4, -pi/6, pi/4, -pi/9, pi/5]; % to define the tilt t=in the segments

%%%%%%%%%%%%%%% CAM parameters %%%%%%%%%%%%%%%

Cam.fps = 100;         % Acquisition rate of camera in frames/s (scalar)
% Cam.rectime = 20;       % Acquisition time in s (scalar)
%%% if use the camera parameters for modelling the noise
Cam.type = 'sCMOS'; %sCMOS or EMCDD or Sim
Camtype = 'Willy_filtered'; %'NCS';
Cam.map = ['/home/tud1006235/Documents/MATLAB_git/5_Sofi_Simulations/sCMOS/' Camtype];
% sCMOS
% EMCCD settings are not used in this version
Cam.gain = 4;          % # of electrons per photons absorbed by the CCD camera
Cam.readout = 1.6;     % root mean square (randn between 0 and 1 -> multiply by readout noise)
Cam.dark_current = 0.06;       % # of electrons per pixel per s at ambient air (+20°C)
Cam.thermal = Cam.dark_current/Cam.fps;     % # of electrons per pixel per frame at ambient air (+20°C)
Cam.QE = 0.7;          % percentage of photons used to generate electrons at 600nm (0.5 at 750nm)
Cam.Qgain = Cam.QE * Cam.gain;   % # of electrons per incoming photon
%%%%%%%%%%%%%%% FLUO EMITTER parameters %%%%%%%%%%%%%%%

%Fluo.dens = 5000;       % Emitter density in emitter/um^2 (scalar)
%Fluo.ontime = 10;      % On-time of emitter in ms (scalar)-30 - 10
%Fluo.offtime = 1000;      % Off-time of emitter in ms (scalar)-600 - 1000
%Fluo.avbleach = 100;    % Average bleach time in s (scalar)
%Fluo.Ion = 1000;         % Average signal/emitter/frame (scalar)

%%%%%%%%%%%%%%% OPTICS parameters %%%%%%%%%%%%%%%

Optic.fwhm_gt = 55;     % FWHM of ground-truth PSF in nm (scalar)-- not used?
Optic.downfactor = 10;  % Downscaling factor (integer)
Optic.fwhm_psf = 270;   % FWHM of optics PSF in nm (scalar)
% Optic.fwhm_out = 2000;     % FWHM of Out-of-focus light in nm (scalar)
Optic.bgstationary = 0;
%15; % weightning factor for out of focus pattern
%%%%%%%%%%%%%%% GT parameters %%%%%%%%%%%%%%%
 % multiple fwhm values for GT of different orders of SOFI
GroundT.downfactor = Optic.downfactor;
GroundT.upfactor = [1 2];
GroundT.fwhm = (Optic.fwhm_psf)./(GroundT.upfactor);
