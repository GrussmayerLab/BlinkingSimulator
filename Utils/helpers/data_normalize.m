clearvars
mainpath = '/home/tud1006235/Documents/Simulated_Data/PxSize_100nm/10_Dens1000_sbr15vs5_nonst_otf2000_on20/Test/Noisy/';
[TifPaths, fileNames] = getTifFilePaths(mainpath, '*.tif');
Imax = 5000;
outpath = [fileparts(mainpath) 'N_max' num2str(Imax) '/'];
mkdir(outpath);
for nf = 1: numel(TifPaths)
    imref = double(parallelReadTiff(TifPaths{nf}));
    mintmp = min(imref(:));
    maxtmp = max(imref(:));
    imref = imref - mintmp;
    imref = uint16(Imax.*imref./max(imref(:)));
    imwritestack(imref, [outpath num2str(nf) '_Norm' fileNames{nf}]);


end