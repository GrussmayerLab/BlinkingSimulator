function SIM2 = downSample(SIM, downfactor, gpu)
    if gpu == 1
        kernel = ones(downfactor);
        SIM_gpu = gpuArray(SIM);
        kernel_gpu = gpuArray(kernel);
        SIM2_conv_gpu = convn(SIM_gpu, kernel_gpu, 'valid');
        SIM2 = gather(SIM2_conv_gpu(1:downfactor:end, 1:downfactor:end, :));
    else
        B = ones(downfactor);
        SIM2 = convn(SIM,B,'valid');
        SIM2 = SIM2(1:downfactor:end,1:downfactor:end,:);
    end
end

