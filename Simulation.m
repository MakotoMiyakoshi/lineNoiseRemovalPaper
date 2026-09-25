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
burstFreq = 'Single';  % or 'Band-pass'

% Signal-burst parameters
burstSD = 1/(10*sqrt(2));
burstDuration = 6*burstSD;
perispike_sec = 0.75;

% Mixing matrix of "brain" and "line noise" independent components
ic_coef = load('ICcoef.mat');
switch chN
    case 19
        coef_brain = ic_coef.coef_brain_19ch;
        coef_linenoise = ic_coef.coef_linenoise_19ch;
    case 32
        coef_brain = ic_coef.coef_brain_32ch;
        coef_linenoise = ic_coef.coef_linenoise_32ch;
    case 64
        coef_brain = ic_coef.coef_brain_64ch;
        coef_linenoise = ic_coef.coef_linenoise_64ch;
    case 128
        coef_brain = ic_coef.coef_brain_128ch;
        coef_linenoise = ic_coef.coef_linenoise_128ch;
end
linenoiseN = size(coef_linenoise,1);

% Nonstationary line noise
ampShift = [pi/(8*sqrt(2)),pi/(16*sqrt(2)),pi/(32*sqrt(2))];
freqShiftAmp = 0.05;
freqShiftPeriod = 16;
freqShiftFreq = 2*pi/freqShiftPeriod;
linenoise = zeros(linenoiseN,pnts);
for linenoiseIdx = 1:linenoiseN
    s = lineFreq + freqShiftAmp*sin(freqShiftFreq*t);
    linenoise(linenoiseIdx,:) = (1.5-sin(ampShift(linenoiseIdx)*t)).*sin(2*pi*cumsum(s)/fs);
end

% Iterate 10 times
for i = 1:size(coef_brain,1)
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
    burstRange = round([burstTime_center-burstDuration/2,burstTime_center+burstDuration/2]*fs);

    % Ground-truth signal
    burst_groundtruth = zeros(1,pnts);
    time_burst = [];
    time_periburst = [];
    rng(i)
    for burstIdx = 1:length(burstTime_center)
        switch burstFreq
            case 'Single'  % Single-frequency burst
                phasedif = 2*pi*rand(1);  % Random phase difference between line noise and each signal-burst
                burst = sin(2*pi*lineFreq*t + phasedif);
            case 'Band-pass'  % Band-pass burst (white noise + band-pass filter)
                burst = randn(1,pnts*3);  % long time points to prevent edge effect of filter
                % EEGLAB-type data preparation
                EEG = [];
                EEG.srate = fs;
                EEG.trials = 1;
                EEG.nbchan = 1;
                EEG.pnts = pnts*3;
                EEG.xmin = t(1);
                EEG.xmax = t(end)*3;
                EEG.times = (1:pnts*3)/fs;
                EEG.chanlocs = [];
                EEG.data = burst;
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
                switch fs
                    case 500
                        EEG = pop_firws(EEG,'fcutoff',[50 70],'ftype','bandpass','wtype','hamming',...
                            'forder',1650,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
                    case 250
                        EEG = pop_firws(EEG,'fcutoff',[50 70],'ftype','bandpass','wtype','hamming',...
                            'forder',826,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
                end
                burst = EEG.data(pnts+1:pnts*2);
        end

        singleBurst = burst .* normpdf(t,burstTime_center(burstIdx),burstSD) * sqrt(2*pi)*burstSD;
        singleBurst(1:burstRange(burstIdx,1)-1) = 0;
        singleBurst(burstRange(burstIdx,2)+1:end) = 0;
        burst_groundtruth = burst_groundtruth + singleBurst;

        time_burst = [time_burst,burstRange(burstIdx,1):burstRange(burstIdx,2)];
        time_periburst = [time_periburst,round(burstRange(burstIdx,1)-perispike_sec*fs):burstRange(burstIdx,1)-1,...
            burstRange(burstIdx,2)+1:round(burstRange(burstIdx,2)+perispike_sec*fs)];
    end
    time_burst_extend = [time_burst,time_periburst];
    time_noburst = setdiff(1:pnts,time_burst_extend);

    % Background white noise
    rng(i)
    whitenoise = randn(chN,pnts);

    % Multi-channel line noise
    linenoise_multich = coef_linenoise'*linenoise;

    % White noise scaling
    snr_mean = mean(rssq(linenoise_multich')./rssq(whitenoise'));
    whitenoise = whitenoise * snr_mean / noiseAmplitude;

    % Signal-burst scaling
    max_amp_burst = max(burst_groundtruth);
    max_amp_linenoise = max(linenoise,[],'all');
    amp_ratio = max_amp_burst/max_amp_linenoise;
    burst_groundtruth = burst_groundtruth * burstAmplitude / amp_ratio;
    
    % Forward-projection of signal-channel signal burst to scalp electrodes
    signal_groundtruth_multich = coef_brain(i,:)'*burst_groundtruth;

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
    switch fs
        case 500
            EEG_notch_n = pop_firws(EEG,'fcutoff',[lineFreq-0.5 lineFreq+0.5],'ftype','bandstop','wtype','hamming',...
                'forder',1650,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
        case 250
            EEG_notch_n = pop_firws(EEG,'fcutoff',[lineFreq-0.5 lineFreq+0.5],'ftype','bandstop','wtype','hamming',...
                'forder',826,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    end
    residualnoise = (EEG_notch_n.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_notchn = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_notchn = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_notchn = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_notchn = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % Wide-band notch filter
    switch fs
        case 500
            EEG_notch_w = pop_firws(EEG,'fcutoff',[lineFreq-2.5 lineFreq+2.5],'ftype','bandstop','wtype','hamming',...
                'forder',330,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
        case 250
            EEG_notch_w = pop_firws(EEG,'fcutoff',[lineFreq-2.5 lineFreq+2.5],'ftype','bandstop','wtype','hamming',...
                'forder',166,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    end
    residualnoise = (EEG_notch_w.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_notchw = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_notchw = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_notchw = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_notchw = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % CleanLine
    EEG_cleanline = pop_cleanline(EEG,'bandwidth',2,'chanlist',1:EEG.nbchan,'computepower',1,'linefreqs',lineFreq,...
        'newversion',1,'normSpectrum',0,'p',0.01,'pad',2,'plotfigures',0,'scanforlines',0,'sigtype','Channels',...
        'taperbandwidth',2,'tau',100,'verb',1,'winsize',4,'winstep',1);
    residualnoise = (EEG_cleanline.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_cleanline = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_cleanline = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_cleanline = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_cleanline = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % Spectrum interpolation
    signal_spectruminterpolation = ft_preproc_dftfilter(signal_contaminated_multich,fs,lineFreq,'dftreplace','neighbour_fft');
    residualnoise = (signal_spectruminterpolation-whitenoise)-signal_groundtruth_multich;
    rmse_burst_spectruminterpolation = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_spectruminterpolation = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_spectruminterpolation = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_spectruminterpolation = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % BLASST
    lineNoiseIn = struct('lineNoiseChannels',1:EEG.nbchan,'Fs',fs,'lineFrequencies',lineFreq,'fScanBandWidth',2,...
        'maximumIterations',10,'scale',4*fs);
    [EEG_blasst,lineNoiseOut] = blasstLineNoise(EEG,lineNoiseIn);
    residualnoise = (EEG_blasst.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_blasst = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_blasst = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_blasst = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_blasst = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % ZapLine
    [y,yy]=nt_zapline(signal_contaminated_multich',lineFreq/fs,3);
    signal_zapline = y';
    residualnoise = (signal_zapline-whitenoise)-signal_groundtruth_multich;
    rmse_burst_zapline = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_zapline = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_zapline = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_zapline = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));

    % ZapLine-plus
    EEG_zaplineplus = pop_zapline_plus(EEG,'noisefreqs',lineFreq,'coarseFreqDetectPowerDiff',4,...
        'chunkLength',0,'adaptiveNremove',1,'fixedNremove',1);
    residualnoise = (EEG_zaplineplus.data-whitenoise)-signal_groundtruth_multich;
    rmse_burst_zaplineplus = mean(sqrt(mean(residualnoise(:,time_burst).^2,2)));
    rmse_periburst_zaplineplus = mean(sqrt(mean(residualnoise(:,time_periburst).^2,2)));
    rmse_burst_extend_zaplineplus = mean(sqrt(mean(residualnoise(:,time_burst_extend).^2,2)));
    rmse_noburst_zaplineplus = mean(sqrt(mean(residualnoise(:,time_noburst).^2,2)));
end
