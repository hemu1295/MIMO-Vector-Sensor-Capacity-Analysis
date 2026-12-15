%% Main results: run after vector_mimo_ray_based
load('vector_mimo_data.mat');
figure('Name','1 Mean rate'); plot(snr_dB,meanC,'-o','LineWidth',1.7); grid on; legend(names,'Location','best'); xlabel('Nominal SNR (dB)'); ylabel('Mean rate (bits/s/Hz)');
figure('Name','2 Scatter');
for k=1:4
 subplot(2,2,k); hold on;
 for s=1:numel(snr_dB)
  scatter(repmat(snr_dB(s),min(100,p.trials),1),C(1:min(100,p.trials),s,k),8,'filled');
 end
 plot(snr_dB,meanC(:,k),'k-o','LineWidth',2); grid on; title(names{k}); xlabel('Nominal SNR (dB)'); ylabel('Rate (bits/s/Hz)');
end
figure('Name','3 Variance');
subplot(1,2,1); plot(snr_dB,varC,'-o','LineWidth',1.5); grid on; legend(names,'Location','best'); xlabel('Nominal SNR (dB)'); ylabel('Rate variance'); title('Random geometry and fading');
subplot(1,2,2); plot(snr_dB,reshape(var(Cfixed,0,1),[],4),'-o','LineWidth',1.5); grid on; legend(names,'Location','best'); xlabel('Nominal SNR (dB)'); ylabel('Rate variance'); title('Fixed geometry, random fading');
figure('Name','4 Rate distributions');
for k=1:4
 subplot(2,2,k); x=C(:,end,k); mu=mean(x); sd=std(x); histogram(x,35,'Normalization','pdf'); hold on;
 if sd>0, z=linspace(min(x),max(x),200); plot(z,exp(-0.5*((z-mu)/sd).^2)/(sqrt(2*pi)*sd),'k','LineWidth',1.5); end
 title(sprintf('%s: mean %.2f, var %.2f',names{k},mu,sd^2)); xlabel(sprintf('Rate at %g dB',snr_dB(end))); ylabel('Density'); grid on;
end
% Gaussian overlay is a fitted descriptive approximation, not analytical proof.
