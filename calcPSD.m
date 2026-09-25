%% PSD calculation
function [psd,f,rmse] = calcPSD(x,fs,window,overlap,nfft)
arguments
    x (:,:) {mustBeNumeric}
    fs {mustBeNumeric}
    window = hamming(fs*10);
    overlap = round(fs*10*0.95);
    nfft = fs*10;
end

chN = size(x,1);
psd = [];
for chIdx = 1:chN
    [pxx,f] = pwelch(x(chIdx,:),window,overlap,nfft,fs);
    psd = [psd,pxx];
end
psd = log(psd);

% RMSE for PSD flattening quantification
fIdx_target = find(f>=59.5 & f<=60.5);
fIdx_surround = find((f>=59.0 & f<59.5) | f>60.5 & f<=61.0);
diff = psd(fIdx_target,:)-mean(psd(fIdx_surround,:),1);
rmse = sqrt(mean(diff.^2,'all'));

psd = mean(psd,2);
end