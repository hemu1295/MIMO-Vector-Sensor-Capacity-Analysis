%% One-factor sweeps, paired random draws, no joint heatmaps.
load('vector_mimo_data.mat','p','names','corrRho','spreadDeg');
rhoList=0:0.1:0.9; spreadList=[0 5 10 20 40 60]; snr=20;
meanRho=zeros(numel(rhoList),4); varRho=meanRho;
meanSpread=zeros(numel(spreadList),4); varSpread=meanSpread;
for i=1:numel(rhoList)
 x=simulate_vector_mimo(p,snr,rhoList(i),spreadDeg,false);
 meanRho(i,:)=reshape(mean(x,1),1,4); varRho(i,:)=reshape(var(x,0,1),1,4);
end
for i=1:numel(spreadList)
 x=simulate_vector_mimo(p,snr,corrRho,spreadList(i),false);
 meanSpread(i,:)=reshape(mean(x,1),1,4); varSpread(i,:)=reshape(var(x,0,1),1,4);
end
figure('Name','5 Spatial correlation at 20 dB');
subplot(1,2,1); plot(rhoList,meanRho,'-o'); grid on; legend(names,'Location','best'); xlabel('Additional correlation parameter'); ylabel('Mean rate');
subplot(1,2,2); plot(rhoList,varRho,'-o'); grid on; legend(names,'Location','best'); xlabel('Additional correlation parameter'); ylabel('Rate variance');
figure('Name','6 Angular perturbation at 20 dB');
subplot(1,2,1); plot(spreadList,meanSpread,'-o'); grid on; legend(names,'Location','best'); xlabel('Angular perturbation parameter (degrees)'); ylabel('Mean rate');
subplot(1,2,2); plot(spreadList,varSpread,'-o'); grid on; legend(names,'Location','best'); xlabel('Angular perturbation parameter (degrees)'); ylabel('Rate variance');
save('vector_mimo_sweeps.mat','rhoList','spreadList','snr','meanRho','varRho','meanSpread','varSpread');
