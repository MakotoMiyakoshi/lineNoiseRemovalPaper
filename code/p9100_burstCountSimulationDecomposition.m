%% p9100_burstCountSimulationDecomposition
% Burst-count simulation of ZapLine and decomposition of its in-burst error.
%
% What this script does
% ---------------------
% 1. Simulates 19-channel data: three line-noise sources with slow amplitude
%    and frequency modulation, white noise, and a 60-Hz target made of N
%    Gaussian-windowed bursts (N = 1, 4, 16, 64), for 10 replicates.
%    The target is scaled in three ways:
%      Fixed amplitude      : fixed per-burst peak amplitude (Fig. 5 design);
%      Energy-matched low   : total target energy fixed at the N = 4 level;
%      Energy-matched high  : total target energy fixed at the N = 16 level.
% 2. Applies ZapLine (nt_zapline, NoiseTools, nremove = 3) and computes the
%    manuscript error metrics (burst, peri-burst and no-signal RMSE; relative
%    L2 target error in burst windows).
% 3. Reproduces ZapLine step by step (smoothing, PCA, bias filter, DSS,
%    regression) and, using the simulation ground truth, evaluates each
%    source with the same realized rejection reference:
%      line residual, target-free reference: line noise left when the
%        rejection reference is rebuilt from the line and noise components
%        only, with the same spatial filter (not re-estimated);
%      target-related line residual: the remaining line residual;
%      target removed (signal distortion): the part of the target that the
%        regression subtracts.
% 4. Writes the supplementary figures and tables.
%
% Gates (hard failures)
% ---------------------
%   Step-by-step ZapLine equals nt_zapline (relative difference < 1e-8).
%   Source-wise removals sum to the full ZapLine correction (< 1e-10);
%     the regression is linear in its input for a fixed reference.
%   Energy-matched targets reach their anchor energy (< 1e-12).
%
% Terminology
% -----------
% detail signal : x - nt_smooth(x, 1/fline); the line band that ZapLine regresses.
% rejectionRef  : detail signal projected onto the nremove removed DSS
%                 components; regressed out of the data by nt_tsr.
% in-burst      : samples inside the true burst windows.
% Total error   : ZapLine output minus (target + white noise).
%
% Simulation provenance
% ---------------------
% The generative model follows the original simulation script of this study
% (Simulation_20260922.m, SHA-256 a30613aab4b391817a65718bfe95de372594e8df3b71967af78e0ba6e84762ff),
% with ZapLine run at nremove = 3, the setting used for Fig. 5 (confirmed by
% the original author; the delivered script contained nremove = 1 in error).
% The 19-channel scalp projections of 10 brain ICs and 3 line-noise ICs,
% taken from empirical resting-state EEG, are embedded verbatim below.
%
% Project layout
% --------------
% Lives directly under <projectRoot>/code/ and writes only to
% <projectRoot>/p9100_burstCountSimulationDecomposition/. No input files.
% Requires NoiseTools at code/external/NoiseTools-34b694f (pinned commit,
% clean checkout). All randomness uses fixed seeds. No GUI.

clear;
clc;
close all;

%% Paths
scriptFullPath = mfilename('fullpath');
if isempty(scriptFullPath)
    error('p9100_burstCountSimulationDecomposition must be executed from its saved .m file.');
end
codeDir = fileparts(scriptFullPath);
projectRoot = fileparts(codeDir);
[~,codeDirName] = fileparts(codeDir);
if ~strcmp(codeDirName,'code')
    error('Place p9100_burstCountSimulationDecomposition.m directly under <projectRoot>/code/.');
end
stageName = 'p9100_burstCountSimulationDecomposition';
outputDir = fullfile(projectRoot,stageName);

%% NoiseTools: pinned commit, clean checkout
noiseToolsRelDir = fullfile('code','external','NoiseTools-34b694f');
noiseToolsDir = fullfile(projectRoot,noiseToolsRelDir);
expectedCommit = '34b694fcccf0c2c13e150fec72068d98262be406';
if exist(noiseToolsDir,'dir') ~= 7
    error('NoiseTools checkout not found: %s',noiseToolsDir);
end
requiredNoiseTools = {'nt_zapline','nt_smooth','nt_pcarot','nt_cov','nt_bias_fft','nt_dss0','nt_tsr'};
addpath(noiseToolsDir,'-begin');
for k = 1:numel(requiredNoiseTools)
    resolved = which(requiredNoiseTools{k});
    expectedPath = fullfile(noiseToolsDir,[requiredNoiseTools{k} '.m']);
    if ~strcmpi(strrep(resolved,'/',filesep),strrep(expectedPath,'/',filesep))
        error('%s resolved outside the pinned checkout: %s',requiredNoiseTools{k},resolved);
    end
end
[gitStatus,gitCommit] = system(sprintf('git -C "%s" rev-parse HEAD',noiseToolsDir));
if gitStatus ~= 0
    error('Could not read NoiseTools git commit.');
end
gitCommit = strtrim(gitCommit);
if ~strcmpi(gitCommit,expectedCommit)
    error('NoiseTools commit %s differs from the pinned commit %s.',gitCommit,expectedCommit);
end
[gitStatus,gitPorcelain] = system(sprintf('git -C "%s" status --porcelain',noiseToolsDir));
if gitStatus ~= 0 || ~isempty(strtrim(gitPorcelain))
    error('NoiseTools checkout is not clean or git status failed.');
end

%% Design parameters
masterSeed = 9100;                 % declared; all draws below reset their own seeds
rng(masterSeed,'twister');

durationSec = 300;
fs = 500;
nSamples = fs*durationSec;
time = (1:nSamples)/fs;
lineFreqHz = 60;
fline = lineFreqHz/fs;
lineToWhiteAmplitudeRatio = 21;
fixedBurstAmplitude = 3;           % peak target / peak line-noise source
burstCounts = [1 4 16 64];
nN = numel(burstCounts);
nChannels = 19;
nReplicates = 10;
nremove = 3;
nLineSources = 3;
burstGaussianSD = 1/(10*sqrt(2));
burstDuration = 6*burstGaussianSD;
periBurstSec = 0.75;
centerSeeds = (1:nReplicates)*100;
phaseWhiteSeeds = 1:nReplicates;

seriesNames = ["Fixed amplitude","Energy-matched low","Energy-matched high"];
seriesLabels = {'Fixed per-burst amplitude','Total energy fixed (N = 4 level)', ...
    'Total energy fixed (N = 16 level)'};
seriesAnchorN = [NaN 4 16];
nSeries = numel(seriesNames);

% ZapLine: nt_zapline defaults, nkeep = channel count (no reduction).
zapParams = struct('nfft',1024,'nkeep',nChannels,'niterations',1);
nHarmonics = floor((1/2)/fline);
biasFrequencies = fline*(1:nHarmonics);

zaplineParityTolerance = 1e-8;
linearityTolerance = 1e-10;
energyTolerance = 1e-12;
tcrit975df9 = 2.2621571627409915;

meanChannelRms = @(X,idx) mean(sqrt(mean(X(idx,:).^2,1)));

%% Embedded empirical 19-channel IC scalp projections
% Brain ICs: 10 x 19 (replicate r uses row r). Line-noise ICs: 3 x 19.
icCoefBrain = [ ...
     0.60074106340046829  1.6150896120003206   1.0492673513657935   1.4838153972634627   0.29668044253028569  0.85834858021686555 -0.39312471883404254 -0.4554657531812108   1.0333811668589181  -1.165330130441304   -0.25857502335117621 -1.0184542469267055  -1.2285035826677719  -0.57717620840397943 -1.2760355617330241   0.34390491369645571 -1.6151890380102096  -0.17282652331313114  1.3557593967858379; ...
    -1.1728944287633729  -1.2575568807282189  -0.92025265497443731 -0.83582412321256117 -0.41809933843620467  0.76744455748537632  0.20783999550201199  1.5413672872373338   1.2849624247177343   0.9037679119963774   2.0681091538408656   1.6383434230596827   0.94032622312907932  0.2927485175990735  -0.12614954061164393 -0.41793594534662998 -0.81171324967134795 -1.1542426817282172  -1.4355230308910709; ...
    -0.35739534355374608 -0.12391153588749027  0.066861047844329877 0.58802951569446305  0.92328573967148231  1.9995537571960029   1.7322724832819159   1.8455199094477679  -0.083548625023995599 1.0463877374519694   0.3588367943967275   0.47480376728301094 -0.52141260137867673 -1.6094033264247178  -1.106093137549039   -1.6031882359012042  -1.4245779369008134  -0.69558936281986994 -0.65844811813323156; ...
     1.1533060360374847   1.116934921700597    1.0446712032738936   0.95964995732508751  0.70649049080725757  0.27365831435299193 -0.10650489036930649 -0.9465727002420502   0.1934255944521934  -1.4489390657077261  -1.1032724172506891  -2.0253427929643628  -2.1267564198760187  -0.48312692113738737 -0.94917379008461045  0.47371742482997936  0.2314085059433201   0.85412124873149087  1.0033821134935381; ...
    -0.12012933773437963 -0.30677638692367565 -0.56777241305774973 -0.71167694558861572 -0.8259124340190569  -1.3131589630522411  -1.3785077429289374  -1.489460151785819    0.48250023483513338 -1.5862254149825317   0.95248809410438351 -0.45825694090322605  1.0691203677840082   2.0490293984197665   1.4790293912821555   1.3276557784177063   1.1543198230341802   0.43927008699742609  0.30171819992946636; ...
    -0.62580666009516817 -0.70715784000143944 -1.0687490677649087  -0.71833950784902501 -0.84076450287907278 -0.5252997324217763  -0.82952120549006259  0.049258607941975042 1.5797376962651204  -0.15431640709808006  1.6105906256658957   0.14014471637619896  0.34171452180996792  2.0545421859062314   0.329963734152392    1.3540389298181477   0.66367232296099987 -0.19771858500516337  0.026464914951383058; ...
    -0.67829599119029682 -0.64095438097354029 -0.3878010443120436  -0.090433765389555831 0.62137965904582348  1.131950489506762    1.5049878958959864   2.559488666767491    0.077857277551874632 2.0660082243193889   0.70059303958539265  0.64832571603319011 -0.52348125799687595 -0.48508668541814637 -0.63852074708318107 -0.82643705337080486 -0.83903684293298952 -0.80404587201469091 -0.91967456206561216; ...
    -1.1640205561992893  -0.69227208870657508 -1.2747174859034109  -0.60952848999100162 -1.0781083056972682   0.39100171376205733 -0.1467541180952345   1.5668790157443575   1.3230291097610354   0.80649322655546285  2.4774026467777457   0.79238796245363907  0.52109104267272388  1.0035315268545129   0.37420837805110041  0.12803098436871108 -0.33656047413747253 -0.74421424183736351 -0.43026989322047199; ...
     0.14291038290929736  0.1299553044688472   0.93425017938768495  0.73579021852424042  1.0989523695338728   0.54398838739638644  1.0376900865277472   0.52895915154283435 -0.87721662068371531  0.99255176015714619 -0.53834003199617564  0.80447458713068354  0.11103686178766778 -2.3248771825283403  -1.0067827448284514  -1.883226985493851   -1.3564686823339007  -0.73261798468264439 -0.72414727183035121; ...
    -0.55578213959280454 -0.89121992591862942 -0.59829736430054825 -0.85787321906263125 -0.75342877124143703 -1.0252383433119467  -0.30458536198337904 -0.5302281610546401  -0.68097042413259423  0.57205686182466298 -0.040877046367760496 2.4591067163951914   3.1795271671887146   0.13036294909965002  1.5916384710561486  -0.594666687724969    0.13329966665905199 -0.31361337071744971 -0.58930858555135524];
icCoefLine = [ ...
     0.43573026000871545  0.5928777530259608   0.93317777385110734 -0.13550129959372997  0.42055465122459051 -2.1035499344122792  -1.1249398834900224  -0.75931479930544821 -3.348778818790874    0.45532891920135793 -1.2415681697019318  -0.25529209368424644  0.44203651229057511  0.10635256158378356  0.29472112568719122  0.52003781299078888  0.55362748694998487  0.21642979029593001 -0.49630452949698334; ...
    -0.83327469765562956 -0.35415749726586415 -0.38007090971765628 -0.016358445985583326 -0.61459683853898994 -0.73090655652701175 -0.87900850824169807  0.13600516655499953  1.9157477509782426  -0.92749892577856952  2.7039964637750202   0.23565628209192235  0.38529530901899739 -0.019728530567394344 0.14269283812474612  0.071262307236643715 -0.097952714174898134 2.6919691959363208   0.55644175511130833; ...
    -0.51184498488566266 -0.042805178983500232 -0.77643093836886667 -0.27966744153711132 -1.2124731578091839   0.28838073076336418  0.71124977884676899  0.6607817439079039   0.84762575621868197  1.6345878318443359   0.53987164430567103  2.0607455285181717   2.1271958952422421   0.43051885494191255  0.8278864277513398  -0.74801759550464775 -0.37725867329093082 -2.5337910478496077  -0.19355476771427657];
if ~isequal(size(icCoefBrain),[nReplicates nChannels]) || ~isequal(size(icCoefLine),[nLineSources nChannels])
    error('Embedded IC matrices have unexpected sizes.');
end

%% Line-noise model
ampShift = [pi/(8*sqrt(2)), pi/(16*sqrt(2)), pi/(32*sqrt(2))];
freqShiftAmp = 0.05;
freqShiftPeriod = 16;
freqShiftFreq = 2*pi/freqShiftPeriod;
lineNoiseSources = zeros(nLineSources,nSamples);
for lineIdx = 1:nLineSources
    instFreq = lineFreqHz + freqShiftAmp*sin(freqShiftFreq*time);
    lineNoiseSources(lineIdx,:) = (1.5-sin(ampShift(lineIdx)*time)) .* sin(2*pi*cumsum(instFreq)/fs);
end
lineNoiseChannels = zeros(nChannels,nSamples);
for lineIdx = 1:nLineSources
    lineNoiseChannels = lineNoiseChannels + icCoefLine(lineIdx,:)'*lineNoiseSources(lineIdx,:);
end
maxAmpLineNoiseSource = max(lineNoiseSources,[],'all');
lineSensor = lineNoiseChannels';

%% Preallocate
nRows = nReplicates*nN*nSeries;
simColNames = {'replicate','brain_topography','burst_center_seed','phase_white_seed', ...
    'burst_count','series_index','nremove','line_noise_source_count', ...
    'target_scale_factor','target_energy','anchor_energy','relative_energy_mismatch', ...
    'target_rms_all','target_rms_burst','peak_source_amplitude','peak_sensor_amplitude', ...
    'absolute_burst_rmse','relative_burst_error','peri_burst_rmse','no_signal_rmse'};
decColNames = {'replicate','burst_count','series_index','n_inBurst_unique','target_scale_factor', ...
    'totalError_rms_inBurst','lineResidual_targetFreeRef_rms_inBurst', ...
    'lineResidual_targetRelated_rms_inBurst','lineResidual_targetRelated_energy_inBurst', ...
    'lineResidualFrac_fullRecord', ...
    'targetRemoved_rms_inBurst','targetRms_inBurst','targetRemovedFrac_inBurst', ...
    'noiseRemoved_rms_inBurst','zapline_parity_relerr','linearity_relerr'};
simCol = struct();
for k = 1:numel(simColNames), simCol.(simColNames{k}) = nan(nRows,1); end
decCol = struct();
for k = 1:numel(decColNames), decCol.(decColNames{k}) = nan(nRows,1); end
seriesCol = strings(nRows,1);
anchorLabelCol = strings(nRows,1);
burstCentersAll = cell(nReplicates,nN);
burstRangesAll = cell(nReplicates,nN);
fixedTargetEnergyAll = zeros(nReplicates,nN);

%% Main loop
fprintf('Running %s: %d conditions.\n',stageName,nRows);
resultRow = 0;
for repIdx = 1:nReplicates
    targetSpatialPattern = icCoefBrain(repIdx,:);

    rng(phaseWhiteSeeds(repIdx),'twister');
    whiteNoise = randn(nChannels,nSamples);
    snrMean = mean(sqrt(sum(lineNoiseChannels.^2,2))./sqrt(sum(whiteNoise.^2,2)));
    whiteNoise = whiteNoise*snrMean/lineToWhiteAmplitudeRatio;
    noiseSensor = whiteNoise';
    lineDetail = lineSensor-nt_smooth(lineSensor,1/fline,zapParams.niterations);
    noiseDetail = noiseSensor-nt_smooth(noiseSensor,1/fline,zapParams.niterations);

    % Pass 1: fixed-amplitude targets for all N (their energies are the anchors).
    fixedSourceWave = cell(1,nN);
    inBurstAll = cell(1,nN);
    periBurstAll = cell(1,nN);
    noBurstAll = cell(1,nN);
    for nIdx = 1:nN
        burstN = burstCounts(nIdx);
        interBurstDistance = 128/burstN;

        timepoints = 10:1/fs:(durationSec-10);
        burstTimeCenter = [];
        rng(centerSeeds(repIdx),'twister');
        halfGapPoints = interBurstDistance/2*fs;
        for burstIdx = 1:burstN
            while true
                idx = randperm(length(timepoints)-2*halfGapPoints,1)+halfGapPoints;
                if (timepoints(idx-halfGapPoints) == timepoints(idx)-interBurstDistance/2) && ...
                        (timepoints(idx+halfGapPoints) == timepoints(idx)+interBurstDistance/2)
                    break;
                end
            end
            burstTimeCenter = [burstTimeCenter; timepoints(idx)]; %#ok<AGROW>
            removeIdx = round(idx-halfGapPoints):round(idx+halfGapPoints);
            timepoints = timepoints(setdiff(1:length(timepoints),removeIdx));
        end
        burstTimeCenter = sort(burstTimeCenter);
        burstRange = round([burstTimeCenter-burstDuration/2, burstTimeCenter+burstDuration/2]*fs);

        sourceWave = zeros(1,nSamples);
        inBurstIdx = [];
        periBurstIdx = [];
        rng(phaseWhiteSeeds(repIdx),'twister');
        for burstIdx = 1:numel(burstTimeCenter)
            phaseDif = 2*pi*rand(1);
            carrier = sin(2*pi*lineFreqHz*time+phaseDif);
            gaussianEnvelope = exp(-0.5*((time-burstTimeCenter(burstIdx))/burstGaussianSD).^2);
            singleBurst = carrier.*gaussianEnvelope;
            singleBurst(1:burstRange(burstIdx,1)-1) = 0;
            singleBurst(burstRange(burstIdx,2)+1:end) = 0;
            sourceWave = sourceWave+singleBurst;
            inBurstIdx = [inBurstIdx, burstRange(burstIdx,1):burstRange(burstIdx,2)]; %#ok<AGROW>
            periBurstIdx = [periBurstIdx, ... %#ok<AGROW>
                round(burstRange(burstIdx,1)-periBurstSec*fs):burstRange(burstIdx,1)-1, ...
                burstRange(burstIdx,2)+1:round(burstRange(burstIdx,2)+periBurstSec*fs)];
        end
        maxAmpBurst = max(sourceWave);
        if maxAmpBurst <= 0
            error('Generated target has non-positive peak: rep=%d N=%d.',repIdx,burstN);
        end
        sourceWave = sourceWave*fixedBurstAmplitude/(maxAmpBurst/maxAmpLineNoiseSource);
        targetChannels = targetSpatialPattern'*sourceWave;

        fixedSourceWave{nIdx} = sourceWave;
        inBurstAll{nIdx} = inBurstIdx;
        periBurstAll{nIdx} = periBurstIdx;
        noBurstAll{nIdx} = setdiff(1:nSamples,[inBurstIdx periBurstIdx]);
        burstCentersAll{repIdx,nIdx} = burstTimeCenter;
        burstRangesAll{repIdx,nIdx} = burstRange;
        fixedTargetEnergyAll(repIdx,nIdx) = sum(targetChannels(:).^2);
    end

    % Pass 2: every N x target scaling.
    for nIdx = 1:nN
        burstN = burstCounts(nIdx);
        inBurstIdx = inBurstAll{nIdx};
        inBurstIdxUnique = unique(inBurstIdx);
        periBurstIdx = periBurstAll{nIdx};
        noBurstIdx = noBurstAll{nIdx};
        baseEnergy = fixedTargetEnergyAll(repIdx,nIdx);

        for seriesIdx = 1:nSeries
            if isnan(seriesAnchorN(seriesIdx))
                targetScale = 1;
                anchorEnergy = NaN;
                energyMismatch = NaN;
                anchorLabel = "none";
            else
                anchorEnergy = fixedTargetEnergyAll(repIdx,burstCounts==seriesAnchorN(seriesIdx));
                targetScale = sqrt(anchorEnergy/baseEnergy);
                anchorLabel = sprintf("fixed-amplitude N=%d",seriesAnchorN(seriesIdx));
            end
            % Same operation order as the original script (scale the
            % fixed-amplitude channel matrix; add noise, line, target), so
            % that results can match it bit for bit.
            sourceWave = fixedSourceWave{nIdx}*targetScale;
            targetSensor = ((targetSpatialPattern'*fixedSourceWave{nIdx})*targetScale)';
            targetEnergy = sum(targetSensor(:).^2);
            if ~isnan(anchorEnergy)
                energyMismatch = abs(targetEnergy-anchorEnergy)/anchorEnergy;
                if energyMismatch >= energyTolerance
                    error('Energy matching failed: rep=%d N=%d series=%s mismatch=%.3g.', ...
                        repIdx,burstN,seriesNames(seriesIdx),energyMismatch);
                end
            end
            dataSensor = noiseSensor+lineSensor+targetSensor;

            % ZapLine as used in the manuscript.
            zaplineReference = nt_zapline(dataSensor,fline,nremove,zapParams);

            % ZapLine step by step.
            dataSmooth = nt_smooth(dataSensor,1/fline,zapParams.niterations);
            dataDetail = dataSensor-dataSmooth;
            [pcaRotation,~] = nt_pcarot(nt_cov(dataDetail,0,[]),zapParams.nkeep,[]);
            [covBase,covBiased] = nt_bias_fft(dataDetail*pcaRotation,biasFrequencies,zapParams.nfft);
            [dssRotation,~,~] = nt_dss0(covBase,covBiased);
            rejectionFilter = pcaRotation*dssRotation(:,1:nremove);
            rejectionRef = dataDetail*rejectionFilter;
            zaplineOutput = dataSmooth+nt_tsr(dataDetail,rejectionRef);

            zaplineRelErr = norm(zaplineOutput-zaplineReference,'fro')/max(norm(zaplineReference,'fro'),eps);
            if zaplineRelErr >= zaplineParityTolerance
                error('Step-by-step ZapLine differs from nt_zapline: rep=%d N=%d series=%s relerr=%.3g.', ...
                    repIdx,burstN,seriesNames(seriesIdx),zaplineRelErr);
            end

            % Manuscript error metrics (from nt_zapline output).
            manuscriptError = zaplineReference-noiseSensor-targetSensor;

            % Source-wise evaluation with the same realized rejection reference.
            targetDetail = targetSensor-nt_smooth(targetSensor,1/fline,zapParams.niterations);
            lineResidual = lineSensor-(lineDetail-nt_tsr(lineDetail,rejectionRef));
            targetRemoved = targetDetail-nt_tsr(targetDetail,rejectionRef);
            noiseRemoved = noiseDetail-nt_tsr(noiseDetail,rejectionRef);
            rejectionRef_targetFree = (lineDetail+noiseDetail)*rejectionFilter;
            lineResidual_targetFreeRef = lineSensor-(lineDetail-nt_tsr(lineDetail,rejectionRef_targetFree));
            lineResidual_targetRelated = lineResidual-lineResidual_targetFreeRef;
            totalError = zaplineOutput-targetSensor-noiseSensor;

            fullCorrection = dataSensor-zaplineOutput;
            linearityRelErr = norm(fullCorrection-(lineSensor-lineResidual+targetRemoved+noiseRemoved),'fro') / ...
                max(norm(fullCorrection,'fro'),eps);
            if linearityRelErr >= linearityTolerance
                error('Source-wise removals do not sum to the ZapLine correction: rep=%d N=%d series=%s relerr=%.3g.', ...
                    repIdx,burstN,seriesNames(seriesIdx),linearityRelErr);
            end

            resultRow = resultRow+1;
            seriesCol(resultRow) = seriesNames(seriesIdx);
            anchorLabelCol(resultRow) = anchorLabel;

            simCol.replicate(resultRow) = repIdx;
            simCol.brain_topography(resultRow) = repIdx;
            simCol.burst_center_seed(resultRow) = centerSeeds(repIdx);
            simCol.phase_white_seed(resultRow) = phaseWhiteSeeds(repIdx);
            simCol.burst_count(resultRow) = burstN;
            simCol.series_index(resultRow) = seriesIdx;
            simCol.nremove(resultRow) = nremove;
            simCol.line_noise_source_count(resultRow) = nLineSources;
            simCol.target_scale_factor(resultRow) = targetScale;
            simCol.target_energy(resultRow) = targetEnergy;
            simCol.anchor_energy(resultRow) = anchorEnergy;
            simCol.relative_energy_mismatch(resultRow) = energyMismatch;
            simCol.target_rms_all(resultRow) = sqrt(mean(targetSensor(:).^2));
            simCol.target_rms_burst(resultRow) = sqrt(mean(targetSensor(inBurstIdx,:).^2,'all'));
            simCol.peak_source_amplitude(resultRow) = max(abs(sourceWave));
            simCol.peak_sensor_amplitude(resultRow) = max(abs(targetSensor),[],'all');
            simCol.absolute_burst_rmse(resultRow) = meanChannelRms(manuscriptError,inBurstIdx);
            simCol.relative_burst_error(resultRow) = ...
                norm(manuscriptError(inBurstIdx,:),'fro')/norm(targetSensor(inBurstIdx,:),'fro');
            simCol.peri_burst_rmse(resultRow) = meanChannelRms(manuscriptError,periBurstIdx);
            simCol.no_signal_rmse(resultRow) = meanChannelRms(manuscriptError,noBurstIdx);

            decCol.replicate(resultRow) = repIdx;
            decCol.burst_count(resultRow) = burstN;
            decCol.series_index(resultRow) = seriesIdx;
            decCol.n_inBurst_unique(resultRow) = numel(inBurstIdxUnique);
            decCol.target_scale_factor(resultRow) = targetScale;
            decCol.totalError_rms_inBurst(resultRow) = meanChannelRms(totalError,inBurstIdx);
            decCol.lineResidual_targetFreeRef_rms_inBurst(resultRow) = meanChannelRms(lineResidual_targetFreeRef,inBurstIdx);
            decCol.lineResidual_targetRelated_rms_inBurst(resultRow) = meanChannelRms(lineResidual_targetRelated,inBurstIdx);
            decCol.lineResidual_targetRelated_energy_inBurst(resultRow) = ...
                sum(lineResidual_targetRelated(inBurstIdxUnique,:).^2,'all');
            decCol.lineResidualFrac_fullRecord(resultRow) = norm(lineResidual,'fro')/norm(lineSensor,'fro');
            decCol.targetRemoved_rms_inBurst(resultRow) = meanChannelRms(targetRemoved,inBurstIdx);
            decCol.targetRms_inBurst(resultRow) = meanChannelRms(targetSensor,inBurstIdx);
            decCol.targetRemovedFrac_inBurst(resultRow) = ...
                decCol.targetRemoved_rms_inBurst(resultRow)/decCol.targetRms_inBurst(resultRow);
            decCol.noiseRemoved_rms_inBurst(resultRow) = meanChannelRms(noiseRemoved,inBurstIdx);
            decCol.zapline_parity_relerr(resultRow) = zaplineRelErr;
            decCol.linearity_relerr(resultRow) = linearityRelErr;

            fprintf('rep %2d | N=%2d | %-19s | relative error %.6f\n',repIdx,burstN, ...
                char(seriesNames(seriesIdx)),simCol.relative_burst_error(resultRow));
        end
    end
end
if resultRow ~= nRows
    error('Unexpected row count.');
end

conditionMetrics = struct2table(simCol);
conditionMetrics.series = seriesCol;
conditionMetrics.energy_anchor = anchorLabelCol;
conditionMetrics = movevars(conditionMetrics,{'series','energy_anchor'},'After','burst_count');
decomposition = struct2table(decCol);
decomposition.series = seriesCol;
decomposition = movevars(decomposition,'series','After','burst_count');

%% Relative L2 target error: slope against log2 N (linear model, as in the energy control)
nSlopeRows = nReplicates*nSeries;
relRep = zeros(nSlopeRows,1); relSeries = strings(nSlopeRows,1); relBeta = zeros(nSlopeRows,1);
row = 0;
for seriesIdx = 1:nSeries
    for repIdx = 1:nReplicates
        mask = conditionMetrics.replicate==repIdx & conditionMetrics.series_index==seriesIdx;
        [thisN,order] = sort(conditionMetrics.burst_count(mask));
        thisError = conditionMetrics.relative_burst_error(mask);
        thisError = thisError(order);
        if ~isequal(thisN(:)',burstCounts)
            error('Incomplete N series: rep=%d series=%s.',repIdx,seriesNames(seriesIdx));
        end
        coef = polyfit(log2(thisN),thisError,1);
        row = row+1;
        relRep(row) = repIdx; relSeries(row) = seriesNames(seriesIdx); relBeta(row) = coef(1);
    end
end
relativeErrorSlopes = table(relRep,relSeries,relBeta, ...
    'VariableNames',{'replicate','series','beta1_relative_error_per_log2N'});

relMean = zeros(nSeries,1); relMedian = zeros(nSeries,1); relSd = zeros(nSeries,1);
relIqr = zeros(nSeries,1); relLo = zeros(nSeries,1); relHi = zeros(nSeries,1);
relMedByN = zeros(nSeries,nN);
for seriesIdx = 1:nSeries
    beta = relBeta(relSeries==seriesNames(seriesIdx));
    relMean(seriesIdx) = mean(beta);
    relMedian(seriesIdx) = median(beta);
    relSd(seriesIdx) = std(beta,0);
    betaSorted = sort(beta);
    relIqr(seriesIdx) = median(betaSorted(6:10))-median(betaSorted(1:5));   % Tukey hinges, n = 10
    relLo(seriesIdx) = relMean(seriesIdx)-tcrit975df9*relSd(seriesIdx)/sqrt(nReplicates);
    relHi(seriesIdx) = relMean(seriesIdx)+tcrit975df9*relSd(seriesIdx)/sqrt(nReplicates);
    for nIdx = 1:nN
        relMedByN(seriesIdx,nIdx) = median(conditionMetrics.relative_burst_error( ...
            conditionMetrics.series_index==seriesIdx & conditionMetrics.burst_count==burstCounts(nIdx)));
    end
end
relativeErrorSlopeSummary = table(seriesNames(:),repmat(nReplicates,nSeries,1),relMean,relMedian, ...
    relSd,relIqr,relLo,relHi,relMedByN(:,1),relMedByN(:,2),relMedByN(:,3),relMedByN(:,4), ...
    'VariableNames',{'series','n_replicates','mean_beta1','median_beta1','sd_beta1', ...
    'iqr_beta1_tukey_hinges','ci95_low','ci95_high','median_relative_error_N1', ...
    'median_relative_error_N4','median_relative_error_N16','median_relative_error_N64'});

%% Decomposition: slope of log2(metric) against log2 N, per series
slopeMetrics = ["totalError_rms_inBurst","lineResidual_targetFreeRef_rms_inBurst", ...
    "lineResidual_targetRelated_rms_inBurst","lineResidual_targetRelated_energy_inBurst", ...
    "lineResidualFrac_fullRecord","targetRemoved_rms_inBurst","targetRemovedFrac_inBurst"];
nM = numel(slopeMetrics);
nDecSlopeRows = nSeries*nM;
slopeSeries = strings(nDecSlopeRows,1); slopeMetric = strings(nDecSlopeRows,1);
slopeMean = nan(nDecSlopeRows,1); slopeSd = nan(nDecSlopeRows,1);
slopeLo = nan(nDecSlopeRows,1); slopeHi = nan(nDecSlopeRows,1);
data = struct();
row = 0;
for seriesIdx = 1:nSeries
    for mIdx = 1:nM
        M = nan(nReplicates,nN);
        for repIdx = 1:nReplicates
            for nIdx = 1:nN
                mask = decomposition.replicate==repIdx & decomposition.burst_count==burstCounts(nIdx) & ...
                    decomposition.series_index==seriesIdx;
                M(repIdx,nIdx) = decomposition.(char(slopeMetrics(mIdx)))(mask);
            end
        end
        if any(~isfinite(M(:))) || any(M(:)<=0)
            error('Non-positive/non-finite values: series=%s metric=%s.',seriesNames(seriesIdx),slopeMetrics(mIdx));
        end
        data(seriesIdx).(char(slopeMetrics(mIdx))) = M;
        beta = zeros(nReplicates,1);
        for repIdx = 1:nReplicates
            coef = polyfit(log2(burstCounts),log2(M(repIdx,:)),1);
            beta(repIdx) = coef(1);
        end
        row = row+1;
        slopeSeries(row) = seriesNames(seriesIdx);
        slopeMetric(row) = slopeMetrics(mIdx);
        slopeMean(row) = mean(beta);
        slopeSd(row) = std(beta,0);
        slopeLo(row) = slopeMean(row)-tcrit975df9*slopeSd(row)/sqrt(nReplicates);
        slopeHi(row) = slopeMean(row)+tcrit975df9*slopeSd(row)/sqrt(nReplicates);
    end
end
decompositionSlopes = table(slopeSeries,slopeMetric,slopeMean,slopeSd,slopeLo,slopeHi, ...
    'VariableNames',{'series','metric','mean_slope','sd_slope','ci95_low','ci95_high'});
fixedSlopes = decompositionSlopes(decompositionSlopes.series==seriesNames(1),:);

%% Fresh output directory (only after all gates pass)
if exist(outputDir,'dir') == 7
    if startsWith(lower([pwd filesep]),lower([outputDir filesep]))
        error('MATLAB current folder is inside the output directory. cd out and rerun.');
    end
    fclose('all');
    [removed,removeMsg] = rmdir(outputDir,'s');
    if ~removed
        error(['Could not remove %s: %s\nA file in it is probably open in another program. ' ...
            'Close it and rerun; do not delete the directory by hand.'],outputDir,removeMsg);
    end
end
[created,createMsg] = mkdir(outputDir);
if ~created
    error('Could not create %s: %s',outputDir,createMsg);
end

%% Figure S1: fixed per-burst amplitude (the Fig. 5 design)
fig = figure('Visible','off','Units','inches','Position',[1 1 13 4.6]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

% (A) in-burst error components, absolute.
nexttile(1);
hold on;
aMetrics = {'lineResidual_targetFreeRef_rms_inBurst','lineResidual_targetRelated_rms_inBurst', ...
    'targetRemoved_rms_inBurst','totalError_rms_inBurst'};
aLabels = {'Line residual, target-free reference','Target-related line residual', ...
    'Target removed (signal distortion)','Total error (manuscript RMSE)'};
aStyles = {'-s','--d','-^','-o'};
aColors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.20 0.63 0.17; 0 0 0];
aWidths = [2.0 2.0 2.0 2.2];
legendOrder = [4 1 2 3];
hA = gobjects(numel(aMetrics),1);
for k = 1:numel(aMetrics)
    hA(k) = plot_replicates_and_center(data(1).(aMetrics{k}),burstCounts,aStyles{k}, ...
        aColors(k,:),aWidths(k),slope_label(aLabels{k},fixedSlopes,aMetrics{k}));
end
% Re-draw target-related markers on top of the total-error line.
plot(burstCounts,exp(mean(log(data(1).lineResidual_targetRelated_rms_inBurst),1)),'d', ...
    'Color',aColors(2,:),'MarkerFaceColor','w','LineWidth',1.5,'HandleVisibility','off');
hold off;
set(gca,'XScale','log','YScale','log');
xticks(burstCounts); xlim([0.8 80]); ylim([3e-4 1.5]);
xlabel('Burst count N'); ylabel('In-burst RMS');
title('(A) In-burst error components');
legend(hA(legendOrder),'Location','southoutside','FontSize',7.5);
box off;

% (B) in-burst energy of the target-related line residual, relative to N = 1.
nexttile(2);
hold on;
M = data(1).lineResidual_targetRelated_energy_inBurst;
hB = plot_replicates_and_center(M./M(:,1),burstCounts,'-o',aColors(2,:),2.0, ...
    slope_label('Target-related line residual',fixedSlopes,'lineResidual_targetRelated_energy_inBurst'));
hBref = plot(burstCounts,ones(size(burstCounts)),'--k','LineWidth',1.2,'DisplayName','constant');
hold off;
set(gca,'XScale','log','YScale','log');
xticks(burstCounts); xlim([0.8 80]);
set_ylim_to_data(M./M(:,1));
xlabel('Burst count N'); ylabel('In-burst energy relative to N = 1');
title('(B) In-burst energy');
legend([hB hBref],'Location','southoutside','FontSize',7.5);
box off;

% (C) in-burst RMS of the same term, relative to N = 1, with N^(-1/2).
nexttile(3);
hold on;
M = data(1).lineResidual_targetRelated_rms_inBurst;
hC = plot_replicates_and_center(M./M(:,1),burstCounts,'-o',aColors(2,:),2.0, ...
    slope_label('Target-related line residual',fixedSlopes,'lineResidual_targetRelated_rms_inBurst'));
hCref = plot(burstCounts,burstCounts.^(-0.5),'--k','LineWidth',1.2,'DisplayName','N^{-1/2}');
hold off;
set(gca,'XScale','log','YScale','log');
xticks(burstCounts); xlim([0.8 80]);
set_ylim_to_data([M./M(:,1); burstCounts.^(-0.5)]);
xlabel('Burst count N'); ylabel('In-burst RMS relative to N = 1');
title('(C) In-burst RMS');
legend([hC hCref],'Location','southoutside','FontSize',7.5);
box off;

format_figure(fig);
exportgraphics(fig,fullfile(outputDir,'figureS1_inBurstErrorDecomposition.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(outputDir,'figureS1_inBurstErrorDecomposition.png'),'Resolution',300);
close(fig);

%% Figure S2: energy control (three target scalings), kept to two panels
% (A) one quantity, three lines (geometric means only; no replicate lines).
% (B) slopes of every summary metric, three markers per row with 95% CI.
seriesColors = [0 0 0; 0.00 0.45 0.74; 0.85 0.33 0.10];
seriesMarkers = {'o','s','^'};

fig2 = figure('Visible','off','Units','inches','Position',[1 1 12 4.8]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

nexttile(1);
hold on;
hS2A = gobjects(nSeries,1);
s2aValues = zeros(nSeries,nN);
for seriesIdx = 1:nSeries
    M = data(seriesIdx).lineResidual_targetRelated_energy_inBurst;
    s2aValues(seriesIdx,:) = exp(mean(log(M),1));
    s = decompositionSlopes(decompositionSlopes.series==seriesNames(seriesIdx) & ...
        decompositionSlopes.metric=="lineResidual_targetRelated_energy_inBurst",:);
    hS2A(seriesIdx) = plot(burstCounts,exp(mean(log(M),1)),['-' seriesMarkers{seriesIdx}], ...
        'Color',seriesColors(seriesIdx,:),'MarkerFaceColor','w','LineWidth',2.0, ...
        'DisplayName',slope_label(seriesLabels{seriesIdx},s,"lineResidual_targetRelated_energy_inBurst"));
end
hold off;
set(gca,'XScale','log','YScale','log');
xticks(burstCounts); xlim([0.8 80]);
% Whole decades on the log axis, so that a <2-fold variation is not
% stretched over the full panel height.
set_ylim_to_decades(s2aValues);
xlabel('Burst count N'); ylabel('In-burst energy (geometric mean)');
title('(A) Target-related line residual');
legend(hS2A,'Location','southoutside','FontSize',7.5);
box off;

forestMetrics = ["totalError_rms_inBurst","lineResidual_targetFreeRef_rms_inBurst", ...
    "lineResidual_targetRelated_rms_inBurst","lineResidual_targetRelated_energy_inBurst", ...
    "lineResidualFrac_fullRecord","targetRemovedFrac_inBurst"];
forestLabels = {'Total error, in-burst RMS','Line residual (target-free ref.), in-burst RMS', ...
    'Target-related line residual, in-burst RMS','Target-related line residual, in-burst energy', ...
    'Line residual, whole record (fraction)','Target removed, in-burst (fraction)'};
nF = numel(forestMetrics);
rowOffsets = [0.22 0 -0.22];
nexttile(2);
hold on;
xline(0,'-','Color',[0.6 0.6 0.6],'HandleVisibility','off');
xline(-0.5,':','Color',[0.4 0.4 0.4],'HandleVisibility','off');
hS2B = gobjects(nSeries,1);
for seriesIdx = 1:nSeries
    yPos = zeros(nF,1); xMean = zeros(nF,1);
    for fIdx = 1:nF
        s = decompositionSlopes(decompositionSlopes.series==seriesNames(seriesIdx) & decompositionSlopes.metric==forestMetrics(fIdx),:);
        yPos(fIdx) = nF-fIdx+1+rowOffsets(seriesIdx);
        xMean(fIdx) = s.mean_slope;
        plot([s.ci95_low s.ci95_high],[yPos(fIdx) yPos(fIdx)],'-','Color',seriesColors(seriesIdx,:), ...
            'LineWidth',1.5,'HandleVisibility','off');
    end
    hS2B(seriesIdx) = plot(xMean,yPos,seriesMarkers{seriesIdx},'Color',seriesColors(seriesIdx,:), ...
        'MarkerFaceColor','w','LineWidth',1.5,'LineStyle','none','DisplayName',seriesLabels{seriesIdx});
end
hold off;
yticks(1:nF); yticklabels(forestLabels(end:-1:1)); ylim([0.5 nF+0.5]);
xlabel('Slope against log_2 N (mean, 95% CI; dotted line: -1/2)');
title('(B) Burst-count slopes');
legend(hS2B,'Location','southoutside','FontSize',7.5);
box off;

format_figure(fig2);
exportgraphics(fig2,fullfile(outputDir,'figureS2_energyControlDecomposition.pdf'),'ContentType','vector');
exportgraphics(fig2,fullfile(outputDir,'figureS2_energyControlDecomposition.png'),'Resolution',300);
close(fig2);

%% Figure S3: relative L2 target error in bursts, per target scaling
% One panel per scaling (replicates grey, median black) plus a panel of the
% replicate-level slopes against log2 N.
relFig = figure('Visible','off','Units','inches','Position',[1 1 9.5 7.2]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
xPos = 1:nN;
panelTitles = {'(A) Fixed per-burst amplitude','(B) Total energy fixed (N = 4 level)', ...
    '(C) Total energy fixed (N = 16 level)'};
for seriesIdx = 1:nSeries
    nexttile(seriesIdx);
    E = nan(nReplicates,nN);
    for repIdx = 1:nReplicates
        for nIdx = 1:nN
            E(repIdx,nIdx) = conditionMetrics.relative_burst_error(conditionMetrics.replicate==repIdx & ...
                conditionMetrics.series_index==seriesIdx & conditionMetrics.burst_count==burstCounts(nIdx));
        end
    end
    hold on;
    for repIdx = 1:nReplicates
        plot(xPos,E(repIdx,:),'-o','Color',[0.72 0.72 0.72],'LineWidth',0.75, ...
            'MarkerSize',3,'MarkerFaceColor',[1 1 1]);
    end
    plot(xPos,median(E,1),['-' seriesMarkers{seriesIdx}],'Color',seriesColors(seriesIdx,:),'LineWidth',2.25, ...
        'MarkerSize',5,'MarkerFaceColor',seriesColors(seriesIdx,:));
    hold off;
    xlim([0.75 nN+0.25]); ylim([0 0.6]);
    xticks(xPos); xticklabels(string(burstCounts));
    xlabel('Burst count N'); ylabel('Relative target error (L2)');
    title(panelTitles{seriesIdx});
    box off;
end
nexttile(4);
hold on;
jitter = linspace(-0.12,0.12,nReplicates)';
for seriesIdx = 1:nSeries
    beta = relBeta(relSeries==seriesNames(seriesIdx));
    boxchart(repmat(seriesIdx,size(beta)),beta,'BoxWidth',0.45,'MarkerStyle','none', ...
        'BoxFaceColor',seriesColors(seriesIdx,:),'BoxFaceAlpha',0.15, ...
        'WhiskerLineColor',seriesColors(seriesIdx,:));
    plot(seriesIdx+jitter,beta,seriesMarkers{seriesIdx},'Color',seriesColors(seriesIdx,:), ...
        'MarkerFaceColor','w','MarkerSize',4,'LineStyle','none');
end
plot([0.5 nSeries+0.5],[0 0],'--','Color',[0.45 0.45 0.45],'LineWidth',1);
hold off;
xlim([0.5 nSeries+0.5]); xticks(1:nSeries);
xticklabels({'Fixed amplitude','Energy N = 4','Energy N = 16'});
ylabel('\beta_1: relative error per log_2 N');
title('(D) Replicate-level burst-count slopes');
box off;
format_figure(relFig);
exportgraphics(relFig,fullfile(outputDir,'figureS3_relativeTargetError.pdf'),'ContentType','vector');
exportgraphics(relFig,fullfile(outputDir,'figureS3_relativeTargetError.png'),'Resolution',300);
close(relFig);



%% Tables
writetable(conditionMetrics,fullfile(outputDir,'simulation_condition_metrics.csv'));
writetable(relativeErrorSlopes,fullfile(outputDir,'relative_error_slopes.csv'));
writetable(relativeErrorSlopeSummary,fullfile(outputDir,'relative_error_slope_summary.csv'));
writetable(decomposition,fullfile(outputDir,'inBurst_error_decomposition.csv'));
writetable(decompositionSlopes,fullfile(outputDir,'decomposition_slopes.csv'));

%% Machine-readable result
config = struct();
config.stage = stageName;
config.source_script = 'Simulation_20260922.m';
config.source_script_sha256 = 'a30613aab4b391817a65718bfe95de372594e8df3b71967af78e0ba6e84762ff';
config.fs = fs;
config.duration_sec = durationSec;
config.channel_count = nChannels;
config.line_frequency_hz = lineFreqHz;
config.line_noise_source_count = nLineSources;
config.noise_amplitude_ratio = lineToWhiteAmplitudeRatio;
config.fixed_burst_amplitude = fixedBurstAmplitude;
config.burst_counts = burstCounts;
config.burst_gaussian_sd_sec = burstGaussianSD;
config.burst_duration_sec = burstDuration;
config.periburst_sec_each_side = periBurstSec;
config.nremove = nremove;
config.n_replicates = nReplicates;
config.center_seeds = centerSeeds;
config.phase_white_seeds = phaseWhiteSeeds;
config.series_names = seriesNames;
config.series_anchor_N = seriesAnchorN;
config.zap_nfft = zapParams.nfft;
config.zap_nkeep = zapParams.nkeep;
config.zap_niterations = zapParams.niterations;
config.nHarmonics = nHarmonics;
config.noise_tools_dir_relative = noiseToolsRelDir;
config.noise_tools_git_commit = gitCommit;
config.matlab_version = version;
config.computer_arch = computer;
config.blas_version = strtrim(version('-blas'));
save(fullfile(outputDir,[stageName '_results.mat']), ...
    'conditionMetrics','relativeErrorSlopes','relativeErrorSlopeSummary', ...
    'decomposition','decompositionSlopes','burstCentersAll','burstRangesAll', ...
    'fixedTargetEnergyAll','icCoefBrain','icCoefLine','lineNoiseSources','config','-v7.3');

%% Run summary
fid = fopen(fullfile(outputDir,'run_summary.txt'),'w');
if fid < 0
    error('Could not open run_summary.txt for writing.');
end
fprintf(fid,'%s run summary\n',stageName);
fprintf(fid,'%s\n\n',repmat('=',1,numel(stageName)+12));
fprintf(fid,'MATLAB: %s | %s | %s\n',version,computer,strtrim(version('-blas')));
fprintf(fid,'NoiseTools commit: %s (clean)\n',gitCommit);
fprintf(fid,'nremove=%d nfft=%d nkeep=%d niterations=%d nHarmonics=%d\n\n', ...
    nremove,zapParams.nfft,zapParams.nkeep,zapParams.niterations,nHarmonics);
fprintf(fid,'Gate, step-by-step vs nt_zapline: max relative difference %.3g (tolerance %.1e)\n', ...
    max(decomposition.zapline_parity_relerr),zaplineParityTolerance);
fprintf(fid,'Gate, source-wise removals vs full correction: max relative difference %.3g (tolerance %.1e)\n', ...
    max(decomposition.linearity_relerr),linearityTolerance);
fprintf(fid,'Gate, energy matching: max relative mismatch %.3g (tolerance %.1e)\n\n', ...
    max(conditionMetrics.relative_energy_mismatch,[],'omitnan'),energyTolerance);

fprintf(fid,'Relative L2 target error in bursts: beta1 per log2 N (mean, SD, t-based 95%% CI; n=10)\n');
for seriesIdx = 1:nSeries
    fprintf(fid,'  %-20s mean % .6f  SD %.6f  [% .6f, % .6f]  medians N=[1 4 16 64] %s\n', ...
        char(seriesNames(seriesIdx)),relMean(seriesIdx),relSd(seriesIdx),relLo(seriesIdx),relHi(seriesIdx), ...
        mat2str(relMedByN(seriesIdx,:),6));
end
fprintf(fid,'\n');

gmMetrics = [slopeMetrics,"noiseRemoved_rms_inBurst"];
for seriesIdx = 1:nSeries
    fprintf(fid,'%s: geometric mean over replicates, N = [1 4 16 64]\n',char(seriesNames(seriesIdx)));
    for mIdx = 1:numel(gmMetrics)
        gm = zeros(1,nN);
        for nIdx = 1:nN
            v = decomposition.(char(gmMetrics(mIdx)))(decomposition.burst_count==burstCounts(nIdx) & ...
                decomposition.series_index==seriesIdx);
            gm(nIdx) = exp(mean(log(v)));
        end
        fprintf(fid,'  %-45s %s\n',char(gmMetrics(mIdx)),mat2str(gm,4));
    end
    fprintf(fid,'\n');
end
fprintf(fid,'Decomposition slopes (log2 metric vs log2 N; mean, SD, t-based 95%% CI; n=10):\n');
for k = 1:height(decompositionSlopes)
    fprintf(fid,'  %-20s | %-45s % .4f  SD %.4f  [% .4f, % .4f]\n',char(decompositionSlopes.series(k)), ...
        char(decompositionSlopes.metric(k)),decompositionSlopes.mean_slope(k),decompositionSlopes.sd_slope(k), ...
        decompositionSlopes.ci95_low(k),decompositionSlopes.ci95_high(k));
end
fclose(fid);

fprintf('Completed %s. Outputs written only to:\n%s\n',stageName,outputDir);

%% Local functions: plotting cosmetics and label formatting
function h = plot_replicates_and_center(M,burstCounts,style,color,width,label)
for repIdx = 1:size(M,1)
    plot(burstCounts,M(repIdx,:),'-','Color',[color 0.25],'LineWidth',0.5,'HandleVisibility','off');
end
h = plot(burstCounts,exp(mean(log(M),1)),style,'Color',color,'MarkerFaceColor','w', ...
    'LineWidth',width,'DisplayName',label);
end

function label = slope_label(name,slopeTable,metricName)
s = slopeTable(slopeTable.metric==metricName,:);
if height(s) ~= 1
    error('slope_label: no unique slope for %s.',metricName);
end
% Three decimals if any value is below 0.05 in magnitude, so that a CI such
% as [-0.004, +0.016] is not printed as [+0.00, +0.02].
if min(abs([s.mean_slope s.ci95_low s.ci95_high])) < 0.05
    nd = 3;
else
    nd = 2;
end
fmt = sprintf('%%s (slope %%+.%df [%%+.%df, %%+.%df])',nd,nd,nd);
label = sprintf(fmt,name,round(s.mean_slope,nd)+0,round(s.ci95_low,nd)+0,round(s.ci95_high,nd)+0);
end

function set_ylim_to_data(M)
% Log-axis limits covering every plotted value, padded by 20%.
v = M(isfinite(M) & M>0);
ylim([min(v)/1.2, max(v)*1.2]);
end

function set_ylim_to_decades(M)
% Log-axis limits at whole decades enclosing every plotted value.
v = M(isfinite(M) & M>0);
lo = 10^floor(log10(min(v)));
hi = 10^ceil(log10(max(v)));
if hi <= lo
    hi = lo*10;
end
ylim([lo hi]);
end

function format_figure(figHandle)
set(figHandle,'Color','w');
allAxes = findall(figHandle,'Type','axes');
for k = 1:numel(allAxes)
    set(allAxes(k),'FontName','Arial','FontSize',9,'LineWidth',0.75,'TickDir','out');
end
end