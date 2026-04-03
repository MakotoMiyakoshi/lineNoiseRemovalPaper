% Signal parameters
len_sec = 300;
fs = 500;
pnts = fs*len_sec;
t = (1:pnts)/fs;
lineFreq = 60;
noiseAmplitude = 21;
burstAmplitude = 3;  % 0.5, 1, or 2
burstN = 1;  % 4, 16, or 64
interBurstDistance = 128/burstN;
chN = 19; % 32, 64, or 128

% Signal-burst parameters
burstType = 'Gaussian';  % or 'Rectangular'
burst_gaussian_sigma = 1/(10*sqrt(2));
burstDuration_gaussian = 6*burst_gaussian_sigma;
burstDuration_rectangular = 0.3;

% Mixing matrix of "brain" independent components
load('ICcoef.mat');
switch chN
    case 19
        ic_coef = ic_coef_19ch;
    case 32
        ic_coef = ic_coef_32ch;
    case 64
        ic_coef = ic_coef_64ch;
    case 128
        ic_coef = ic_coef_128ch;
end

% Nonstationary line noise
ampShift = pi/(8*sqrt(2));
freqShiftAmp = 0.05;
freqShiftPeriod = 16;
freqShiftFreq = 2*pi/freqShiftPeriod;
s = lineFreq + freqShiftAmp*sin(freqShiftFreq*t);
linenoise = (1.5-sin(ampShift*t)).*sin(2*pi*cumsum(s)/fs);

% Iterate 10 times
for i = 1:10
    % Signal-burst centers
    timepoints = 10:1/fs:(len_sec-10);
    burstTime_center = [];
    rng(i*100)
    for burstIdx = 1:burstN
        while (1)
            idx = randperm(length(timepoints)-2*interBurstDistance/2*fs,1)+interBurstDistance/2*fs;
            if (timepoints(idx-interBurstDistance/2*fs)==timepoints(idx)-interBurstDistance/2) && ...
                    (timepoints(idx+interBurstDistance/2*fs)==timepoints(idx)+interBurstDistance/2)
                break
            end
        end
        burstTime_center = [burstTime_center; timepoints(idx)];
        timepoints = timepoints(setdiff(1:length(timepoints),round(idx-interBurstDistance/2*fs):round(idx+interBurstDistance/2*fs)));
    end
    burstTime_center = sort(burstTime_center);

    % Signal-burst time points
    switch burstType
        case 'Gaussian'
            burstRange = round([burstTime_center-burstDuration_gaussian/2,burstTime_center+burstDuration_gaussian/2]*fs);
        case 'Rectangular'
            burstRange = round([burstTime_center-burstDuration_rectangular/2+1/fs,burstTime_center+burstDuration_rectangular/2]*fs);
    end

    % Ground-truth signal
    burst_groundtruth = zeros(1,pnts);
    time_burst = [];
    rng(i)
    for burstIdx = 1:length(burstTime_center)
        phasedif = 2*pi*rand(1);  % Random phase difference between line noise and each signal-burst
        burst = sin(2*pi*lineFreq*t + phasedif);

        switch burstType
            case 'Gaussian'
                singleBurst = burst .* normpdf(t,burstTime_center(burstIdx),burst_gaussian_sigma) * sqrt(2*pi)*burst_gaussian_sigma;
                singleBurst(1:burstRange(burstIdx,1)-1) = 0;
                singleBurst(burstRange(burstIdx,2)+1:end) = 0;
                burst_groundtruth = burst_groundtruth + singleBurst;
            case 'Rectangular'
                singleBurst = zeros(1,pnts);
                singleBurst(burstRange(burstIdx,1):burstRange(burstIdx,2)) = burst(burstRange(burstIdx,1):burstRange(burstIdx,2));
                burst_groundtruth = burst_groundtruth + singleBurst;
        end

        time_burst = [time_burst,burstRange(burstIdx,1):burstRange(burstIdx,2)];
    end
    time_noburst = setdiff(1:pnts,time_burst);

    % Background white noise
    rng(i)
    whitenoise = randn(chN,pnts);

    % Multi-channel line noise
    randomcoef = randn(chN,1);
    linenoise_multich = linenoise.*randomcoef;

    % White noise scaling
    snr_mean = mean(rssq(linenoise_multich')./rssq(whitenoise'));
    whitenoise = whitenoise * snr_mean / noiseAmplitude;

    % Signal-burst scaling
    max_amp_burst = max(burst_groundtruth);
    max_amp_linenoise = max(linenoise);
    amp_ratio = max_amp_burst/max_amp_linenoise;
    burst_groundtruth = burst_groundtruth * burstAmplitude / amp_ratio;
    
    % Forward-projection of signal-channel signal burst to scalp electrodes
    signal_groundtruth_multich = ic_coef(i,:)'*burst_groundtruth;

    % Contaminted multi-channel signals
    signal_contaminated_multich = whitenoise + linenoise_multich + signal_groundtruth_multich;

    % EEGLAB-type data preparation
    EEG = [];
    EEG.srate = fs;
    EEG.trials = 1;
    EEG.nbchan = chN;
    EEG.pnts = pnts;
    EEG.xmin = t(1);
    EEG.xmax = t(end);
    EEG.times = t;
    EEG.chanlocs = [];
    EEG.data = signal_contaminated_multich;
    EEG.chanlocs = [];
    EEG.icaact = [];
    EEG.icawinv = [];
    EEG.icasphere = [];
    EEG.icaweights = [];
    EEG.icachansind = [];
    EEG.event = [];
    EEG.urevent = [];
    EEG.setname = '';
    EEG.etc = [];

    % Narrow-band notch filter
    EEG_notch_n = pop_firws(EEG,'fcutoff',[lineFreq-0.5 lineFreq+0.5],'ftype','bandstop','wtype','hamming',...
        'forder',1650,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    residualnoise = (EEG_notch_n.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_notchn = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_notchn = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % Wide-band notch filter
    EEG_notch_w = pop_firws(EEG,'fcutoff',[lineFreq-2.5 lineFreq+2.5],'ftype','bandstop','wtype','hamming',...
        'forder',330,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    residualnoise = (EEG_notch_w.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_notchw = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_notchw = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % CleanLine
    EEG_cleanline = pop_cleanline(EEG,'bandwidth',2,'chanlist',1:EEG.nbchan,'computepower',1,'linefreqs',lineFreq,...
        'newversion',1,'normSpectrum',0,'p',0.01,'pad',2,'plotfigures',0,'scanforlines',0,'sigtype','Channels',...
        'taperbandwidth',2,'tau',100,'verb',1,'winsize',4,'winstep',1);
    residualnoise = (EEG_cleanline.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_cleanline = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_cleanline = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % Spectrum interpolation
    signal_spectruminterpolation = ft_preproc_dftfilter(signal_contaminated_multich,fs,lineFreq,'dftreplace','neighbour_fft');
    residualnoise = (signal_spectruminterpolation-whitenoise)-signal_groundtruth_multich;
    rmse_burst_spectruminterpolation = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_spectruminterpolation = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % BLASST
    lineNoiseIn = struct('lineNoiseChannels',1:EEG.nbchan,'Fs',fs,'lineFrequencies',lineFreq,'fScanBandWidth',2,...
        'maximumIterations',10,'scale',4*fs);
    [EEG_blasst,lineNoiseOut] = blasstLineNoise(EEG,lineNoiseIn);
    residualnoise = (EEG_blasst.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_blasst = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_blasst = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % ZapLine
    [y,yy]=nt_zapline(signal_contaminated_multich',lineFreq/fs,1);
    signal_zapline = y';
    residualnoise = (signal_zapline-whitenoise)-signal_groundtruth_multich;
    rmse_burst_zapline = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_zapline = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % ZapLine-plus
    EEG_zaplineplus = pop_zapline_plus(EEG,'noisefreqs',lineFreq,'coarseFreqDetectPowerDiff',4,...
        'chunkLength',0,'adaptiveNremove',1,'fixedNremove',1);
    residualnoise = (EEG_zaplineplus.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_zaplineplus = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_noburst_zaplineplus = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));
end

