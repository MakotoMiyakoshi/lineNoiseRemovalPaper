
allRaw = dir('*.raw');

lineFreq = 60;  % [Hz]

for rawIdx = 1:length(allRaw)
    %% Preporcessing
    % Import EEG data.
    rawName = allRaw(rawIdx).name;
    rawPath = allRaw(rawIdx).folder;
    EEG = pop_fileio([rawPath filesep rawName], 'dataformat','auto');

    % Cut the first and the last 3 sec.
    EEG = pop_select(EEG,'time',[3 EEG.xmax-3]);

    % Import channel info.
    EEG = pop_chanedit(EEG,'load',{'GSN-HydroCel-129.sfp','filetype','autodetect'},'delete',132); % Delete Cz, the initial reference.

    % Downsample the data with the aggressive 120Hz stopper as anti-aliasing.
    EEG = pop_firws(EEG,'fcutoff',110,'ftype','lowpass','wtype','hamming','forder',330,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    EEG = pop_resample(EEG,250);

    % Spectrum interpolation requires that the data length fits complete cycles of the powerline frequency.
    n = round(floor(EEG.pnts .* (lineFreq./EEG.srate/3 + 100*eps)) .* 3*EEG.srate./lineFreq);
    EEG = pop_select(EEG,'nopoint',[n+1 EEG.pnts]);

    % High-pass filter at 1.5 Hz cutoff (TBW 1.0)
    EEG = pop_firws(EEG,'fcutoff',1.5,'ftype','highpass','wtype','hamming','forder',826,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);


    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%% Exception for 1141. %%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%
    if contains(rawName, '1141_rest.raw')
        EEGorig = EEG;

        % Detect outlier channels: Use 20% trimming.
        robustThreshold = prctile(EEG.data', 80);
        dataStats = zeros(EEG.nbchan,1); % mean, SD
        for chIdx = 1:EEG.nbchan
            inclusiveMask = abs(EEG.data(chIdx,:))<robustThreshold(chIdx);
            selectedData = EEG.data(chIdx,inclusiveMask);

            dataStats(chIdx,:) = std(selectedData);
        end
        channelRejectionThreshold = mean(dataStats)+3*std(dataStats);
        largeAmplitudeChannelIdx  = find(dataStats>channelRejectionThreshold);
        flatChannelIdx = find(dataStats<0.1);
        excludingChannelIdx = [flatChannelIdx largeAmplitudeChannelIdx];
        EEG.etc.rejectedChannelIdx = excludingChannelIdx;

        % Reject the channel.
        EEG = pop_select(EEG,'nochannel',excludingChannelIdx);

        % Interpolate the rejected channels.
        EEG = pop_interp(EEG,EEGorig.chanlocs,'spherical');
    end

    % ---------------------------------------------------------------------
    %% Apply different algorithms
    % Raw data
    [psd_raw,f] = calcPSD(EEG.data,EEG.srate);
    [spec_raw,f,t,rmse_raw,pseudoBaseline] = calcSpec(EEG.data,EEG.srate);

    % Narrow-band notch filter
    EEG_notch_n = pop_firws(EEG,'fcutoff',[lineFreq-0.5 lineFreq+0.5],'ftype','bandstop','wtype','hamming',...
        'forder',826,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    [psd_notchn,f] = calcPSD(EEG_notch_n.data,EEG_notch_n.srate);
    [spec_notchn,f,t,rmse_notchn] = calcSpec(EEG_notch_n.data,EEG_notch_n.srate,pseudoBaseline);

    % Wide-band notch filter
    EEG_notch_w = pop_firws(EEG,'fcutoff',[lineFreq-2.5 lineFreq+2.5],'ftype','bandstop','wtype','hamming',...
        'forder',166,'minphase',0,'usefftfilt',0,'plotfresp',0,'causal',0);
    [psd_notchw,f] = calcPSD(EEG_notch_w.data,EEG_notch_w.srate);
    [spec_notchw,f,t,rmse_notchw] = calcSpec(EEG_notch_w.data,EEG_notch_w.srate,pseudoBaseline);

    % CleanLine
    EEG_cleanline = pop_cleanline(EEG,'bandwidth',2,'chanlist',1:EEG.nbchan,'computepower',1,'linefreqs',lineFreq,...
        'newversion',1,'normSpectrum',0,'p',0.01,'pad',2,'plotfigures',0,'scanforlines',0,'sigtype','Channels',...
        'taperbandwidth',2,'tau',100,'verb',1,'winsize',4,'winstep',1);
    [psd_cleanline,f] = calcPSD(EEG_cleanline.data,EEG_cleanline.srate);
    [spec_cleanline,f,t,rmse_cleanline] = calcSpec(EEG_cleanline.data,EEG_cleanline.srate,pseudoBaseline);

    % Spectrum interpolation
    signal_spectruminterpolation = ft_preproc_dftfilter(EEG.data,EEG.srate,lineFreq,'dftreplace','neighbour_fft');
    [psd_spectruminterpolation,f] = calcPSD(signal_spectruminterpolation,EEG.srate);
    [spec_spectruminterpolation,f,t,rmse_spectruminterpolation] = calcSpec(signal_spectruminterpolation,EEG.srate,pseudoBaseline);

    % BLASST
    lineNoiseIn = struct('lineNoiseChannels',1:EEG.nbchan,'Fs',EEG.srate,'lineFrequencies',lineFreq,'fScanBandWidth',2,...
        'maximumIterations',10,'scale',4*EEG.srate);
    [EEG_blasst,lineNoiseOut] = blasstLineNoise(EEG,lineNoiseIn);
    [psd_blasst,f] = calcPSD(EEG_blasst.data,EEG_blasst.srate);
    [spec_blasst,f,t,rmse_blasst] = calcSpec(EEG_blasst.data,EEG_blasst.srate,pseudoBaseline);

    % ZapLine
    for zapline_nrem = 1:30
        [y,yy]=nt_zapline(EEG.data',lineFreq/EEG.srate,zapline_nrem);
        signal_zapline = y';
        [psd_zapline,f,rmse_psd_zapline] = calcPSD(signal_zapline,EEG.srate);
        [spec_zapline,f,t,rmse_zapline] = calcSpec(signal_zapline,EEG.srate,pseudoBaseline);
    end

    % ZapLine-plus
    EEG_zaplineplus = pop_zapline_plus(EEG,'noisefreqs',lineFreq,'coarseFreqDetectPowerDiff',4,...
        'chunkLength',0,'adaptiveNremove',1,'fixedNremove',1);
    [psd_zaplineplus,f] = calcPSD(EEG_zaplineplus.data,EEG_zaplineplus.srate);
    [spec_zaplineplus,f,t,rmse_zaplineplus] = calcSpec(EEG_zaplineplus.data,EEG_zaplineplus.srate,pseudoBaseline);
end
