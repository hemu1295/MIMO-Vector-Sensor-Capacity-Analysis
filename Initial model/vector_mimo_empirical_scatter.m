%% Reference versus empirical rate: inspired by Ge et al., CCA Fig. 2
% Standalone; same provisional channel model as revised simulation.
% MATLAB R2016b+. No toolbox required. This is plug-in rate estimation,
% not achievable rate with imperfect CSI or reproduction of CCA.
clear; clc; close all; rng(2026,'twister');
M=2; N=2; L=5; dTx=.5; dRx=.5; spread=20;
K=160; T=500; rhoList=0:.025:.9; snrList=[5 10 15];
rmseSNR=-5:5:20; allSNR=unique([snrList rmseSNR]);
names={'NN','VN','NV','VV'}; colors=[.75 0 .65; .1 .3 .85; .85 .1 .1];
% Freeze geometry and fading for the entire experiment.
cr=direction(); ct=direction(); dr=randn(2,L); dt=randn(2,L);
a=(randn(L,1)+1i*randn(L,1))/sqrt(2); H0=zeros(3*N,3*M);
for l=1:L
    ur=perturb(cr,dr(:,l),spread); ut=perturb(ct,dt(:,l),spread);
    B=(eye(3)-ur*ur.')*(eye(3)-ut*ut.');
    ar=exp(1i*2*pi*dRx*(0:N-1)'*ur(2));
    at=exp(1i*2*pi*dTx*(0:M-1)'*ut(2));
    H0=H0+a(l)/sqrt(L)*kron(ar*at',B);
end
R=zeros(numel(rhoList),numel(allSNR),4);
E=zeros(T,numel(rhoList),numel(allSNR),4); mseH=zeros(numel(allSNR),4);
% Reuse standard noise draws across SNR and correlation for paired comparison.
% Independent noise across repetitions. LS sufficient statistic is exact:
% X X^H = K*Pt/nt I, noise variance=1, Hhat=H+sqrt(nt/(K*Pt))*Z.
for k=1:4
    H=channel(H0,M,N,0,k); [nr,nt]=size(H);
    Z=(randn(nr,nt,T)+1i*randn(nr,nt,T))/sqrt(2);
    for j=1:numel(rhoList)
        H=channel(H0,M,N,rhoList(j),k);
        for s=1:numel(allSNR)
            g=10^(allSNR(s)/10); R(j,s,k)=rate(H,g);
            scale=sqrt(nt/(K*g));
            for t=1:T
                E(t,j,s,k)=rate(H+scale*Z(:,:,t),g);
            end
            mseH(s,k)=nr*nt^2/(K*g); % theoretical E||Hhat-H||_F^2
        end
    end
end
figure('Name','Reference and empirical rate vs correlation','Color','w');
for k=1:4
    subplot(2,2,k); hold on; grid on; h=gobjects(1,6); labels=cell(1,6);
    for q=1:3
        s=find(allSNR==snrList(q));
        % Plot 12 of 500 trials per setting for legibility; no jitter.
        yy=E(1:12,:,s,k); xx=repmat(rhoList,12,1);
        h(2*q)=plot(xx(:),yy(:),'.','Color',colors(q,:),'MarkerSize',5);
        h(2*q-1)=plot(rhoList,R(:,s,k),'-','Color',colors(q,:),'LineWidth',1.8);
        labels{2*q-1}=sprintf('%d dB reference',snrList(q));
        labels{2*q}=sprintf('%d dB empirical',snrList(q));
    end
    title(names{k}); xlabel('Additional spatial correlation parameter'); ylabel('Rate (bits/s/Hz)');
    legend(h,labels,'Location','best');
end
% Error measured at baseline rho=0.15, all 500 noise trials.
[~,j]=min(abs(rhoList-.15)); RMSE=zeros(numel(rmseSNR),4); bias=RMSE; SD=RMSE;
for k=1:4
    for q=1:numel(rmseSNR)
        s=find(allSNR==rmseSNR(q)); err=E(:,j,s,k)-R(j,s,k);
        RMSE(q,k)=sqrt(mean(err.^2)); bias(q,k)=mean(err); SD(q,k)=std(err);
    end
end
figure('Name','Rate estimation RMSE','Color','w');
plot(rmseSNR,RMSE,'-o','LineWidth',1.5); grid on;
xlabel('Nominal SNR (dB)'); ylabel('Rate estimation RMSE (bits/s/Hz)');
title(sprintf('Fixed channel, %d pilots, correlation %.2f',K,rhoList(j))); legend(names,'Location','best');
disp('Rate estimation RMSE: rows correspond to rmseSNR'); disp(array2table([rmseSNR(:) RMSE],'VariableNames',[{'SNR_dB'} names]));
disp('Signed estimation bias:'); disp(array2table([rmseSNR(:) bias],'VariableNames',[{'SNR_dB'} names]));
save('vector_mimo_empirical_data.mat','R','E','rhoList','allSNR','snrList','rmseSNR','RMSE','bias','SD','mseH','H0','K','T','names');
function H=channel(H0,M,N,rho,k)
Lt=kron(chol(rho.^abs((0:M-1)'-(0:M-1)),'lower'),eye(3));
Lr=kron(chol(rho.^abs((0:N-1)'-(0:N-1)),'lower'),eye(3));
A=Lr*H0*Lt'; ix=1:3:3*N; jx=1:3:3*M;
Hs={A(ix,jx),A(ix,:),A(:,jx),A}; H=Hs{k};
end
function c=rate(H,g)
c=sum(log2(1+g/size(H,2)*svd(H).^2));
end
function u=direction()
z=2*rand-1; a=2*pi*rand; u=[sqrt(1-z*z)*cos(a);sqrt(1-z*z)*sin(a);z];
end
function u=perturb(c,d,s)
ref=[0;0;1]; if abs(c(3))>=.9, ref=[1;0;0]; end
e=cross(c,ref); e=e/norm(e); f=cross(c,e); u=c+(s*pi/180)*(e*d(1)+f*d(2)); u=u/norm(u);
end
