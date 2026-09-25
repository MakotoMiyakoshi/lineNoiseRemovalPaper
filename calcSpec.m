%% Spectrogram
function [spec,f,t,rmse,pseudoBaseline] = calcSpec(x,fs,pseudoBaseline,window,overlap,nfft)
arguments
    x (:,:) {mustBeNumeric}
    fs {mustBeNumeric}
    pseudoBaseline = [];
    window = hamming(fs*10);
    overlap = round(fs*10*0.95);
    nfft = fs*10;
end

chN = size(x,1);
spec = [];
for chIdx = 1:chN
    [s,f,t,ps] = spectrogram(x(chIdx,:),window,overlap,nfft,fs,'onesided','psd');
    spec = [spec; reshape(ps,1,length(f),length(t))];
end
spec = log(spec);

% RMSE
fIdx_target = find(f>=59.5 & f<=60.5);
fIdx_surround = find((f>=59.0 & f<59.5) | f>60.5 & f<=61.0);
if isempty(pseudoBaseline)
    pseudoBaseline = spec(:,fIdx_surround,:);
    pseudoBaseline = squeeze(mean(pseudoBaseline,2));
end
diff = spec(:,fIdx_target,:)-reshape(pseudoBaseline,chN,1,length(t));
rmse = sqrt(mean(diff.^2,'all'));

spec = squeeze(mean(spec,1));
end