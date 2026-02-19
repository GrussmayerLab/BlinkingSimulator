function y=generate_psf_imdecor(gama,w,kernelRadius_user)
gama=gama/(2.335); % gama is fwhm, new gama is sigma
kernelRadius_default = ceil(gama* sqrt(-2* log(0.0002)))+1; % if the kernel radius is not defined instead of fwhm, use fw at 0.0002 of the maximum
kernelRadius = kernelRadius_default*w;

ii=-kernelRadius:kernelRadius;
rsf_x=1/2*(erf((ii+0.5)./(sqrt(2).*gama))-erf((ii-0.5)./(sqrt(2).*gama)));
kernel= rsf_x'* rsf_x;
y=kernel./sum(kernel(:));
end