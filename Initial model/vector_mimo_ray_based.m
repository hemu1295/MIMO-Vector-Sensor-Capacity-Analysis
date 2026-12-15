%% Main simulation: run first. MATLAB R2016b or newer.
clear; clc; close all;
p=struct('M',2,'N',2,'L',5,'trials',5000,'dTx',0.5,'dRx',0.5,'seed',2026);
snr_dB=-5:5:20; corrRho=0.15; spreadDeg=20;
names={'NN','VN','NV','VV'};
[C,gain,ranks]=simulate_vector_mimo(p,snr_dB,corrRho,spreadDeg,false);
% Diagnostic: same angles in every trial, but fading still varies.
[Cfixed,gainFixed]=simulate_vector_mimo(p,snr_dB,corrRho,spreadDeg,true);
meanC=reshape(mean(C,1),[],4); varC=reshape(var(C,0,1),[],4);
assert(all(isfinite(C(:))) && all(C(:)>=0));
d=diff(C,1,2); assert(all(d(:)>=-1e-10));
d=C(:,:,3)-C(:,:,1); assert(all(d(:)>=-1e-10));
d=C(:,:,4)-C(:,:,2); assert(all(d(:)>=-1e-10));
% Actual ensemble-average received SNR per port = nominal SNR * mean gain.
% Do not independently normalize configurations: that changes comparison.
disp(array2table([mean(gain,1)' mean(ranks,1)' meanC(end,:)' varC(end,:)'], ...
 'RowNames',names,'VariableNames',{'MeanChannelGain','MeanRank','MeanRate20dB','Variance20dB'}));
disp(array2table(10*log10(mean(gain,1))+snr_dB(:),'VariableNames',names,'RowNames',cellstr(num2str(snr_dB(:)))));
save('vector_mimo_data.mat','p','snr_dB','corrRho','spreadDeg','names','C','Cfixed','gain','gainFixed','ranks','meanC','varC');
