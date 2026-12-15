% Ge, Kirsteins, Wang: ICASSP 2009, Fig. 2 (two sources).
% Reconstructed experiment, not original authors' code.
clear; clc; close all; rng(2026,'twister');
N=8; K=160; snrDB=[15 10 5]; rho=0:0.005:1;
% Fig. 2 caption gives the two signal-mode energies at each array.
ex=[8.60 7.40]; ey=[8.64 7.36];
% Construct equivalent orthogonal signal modes with these exact energies.
% This avoids guessing array spacing or steering phase conventions.
% For spatially white noise, CCA is invariant to unitary basis changes.
a=exp(1j*pi*(0:N-1)'*sind([15 65]));
[U,~]=qr(a,0);
Ax=U*diag(sqrt(ex)); Ay=U*diag(sqrt(ey));
% Independent unit-variance proper complex Gaussian source modes.
cn=@(m,n) (randn(m,n)+1j*randn(m,n))/sqrt(2);
ana=zeros(2,numel(rho),3); emp=ana;
for s=1:3
    g=10^(snrDB(s)/10); % source power / per-sensor noise power
    etaX=g*ex; etaY=g*ey;
    slope=sqrt(etaX./(1+etaX).*etaY./(1+etaY));
    ana(:,:,s)=slope(:)*rho;
    for j=1:numel(rho)
        r=rho(j);
        S=cn(2,K); T=r*S+sqrt(1-r^2)*cn(2,K);
        X=sqrt(g)*Ax*S+cn(N,K);
        Y=sqrt(g)*Ay*T+cn(N,K);
        X=X-mean(X,2); Y=Y-mean(Y,2);
        % Estimated two-dimensional signal subspaces.
        [Vx,~,~]=svd(X,'econ'); [Vy,~,~]=svd(Y,'econ');
        Xr=Vx(:,1:2)'*X; Yr=Vy(:,1:2)'*Y;
        % Sample CCA via orthonormal bases of snapshot-space row spans.
        [Qx,~]=qr(Xr',0); [Qy,~]=qr(Yr',0);
        emp(:,j,s)=svd(Qx'*Qy);
    end
end
figure('Color','w','Position',[100 100 720 800]);
colors=[1 0 0;0 0 1;0.75 0 0.75]; marks={'+','^','o'};
for mode=1:2
    subplot(2,1,mode); hold on; box on;
    h=gobjects(1,6); labels=cell(1,6);
    for s=1:3
        h(2*s-1)=plot(rho,ana(mode,:,s),'-','Color',colors(s,:),'LineWidth',1.2);
        h(2*s)=plot(rho,emp(mode,:,s),marks{s},'Color',colors(s,:),'MarkerSize',3,'LineStyle','none');
        labels{2*s-1}=sprintf('%d dB (ana.)',snrDB(s));
        labels{2*s}=sprintf('%d dB (sim.)',snrDB(s));
    end
    axis([0 1 0 1]); xticks(0:.1:1); yticks(0:.1:1);
    xlabel('|\rho|'); ylabel(sprintf('k(%d)',mode));
    legend(h,labels,'Location','northwest','FontSize',8);
end
save('CCA_Figure2_data.mat','rho','snrDB','ana','emp','ex','ey','K');
