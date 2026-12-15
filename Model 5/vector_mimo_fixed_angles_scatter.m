clear; clc; close all; rng(2026,'twister');
% Ge et al. (2002), Eq. 12, extended to three electric dipoles/site.
% Common global direction parameters, not literal symmetric reflections.
M=2; N=2; d=.5; L=5; trials=5000;
az=[15 65 110 155 230]; el=[0 20 -25 35 -15];
snrDB=-10:1:25; pdfSNR=[1 10]; gamma=10.^(snrDB/10);
D=zeros(3*N,3*M,L);
for l=1:L
 u=[cosd(el(l))*cosd(az(l));cosd(el(l))*sind(az(l));sind(el(l))];
 P=eye(3)-u*u.';
 aT=exp(1i*2*pi*d*(0:M-1).'*u(2));
 aR=exp(1i*2*pi*d*(0:N-1).'*u(2));
 D(:,:,l)=kron(aR*aT',P)/sqrt(L);
end
names={'NN','VN','NV','VV'}; ix=1:3:3*M; iy=1:3:3*N;
C=zeros(trials,numel(snrDB),4);
for t=1:trials
 alpha=randn(L,1)+1i*randn(L,1); % E|alpha|^2=2
 H=reshape(reshape(D,3*N*3*M,L)*alpha,3*N,3*M);
 A={H(iy,ix),H(iy,:),H(:,ix),H};
 for k=1:4
  s=svd(A{k}).^2; nt=size(A{k},2);
  C(t,:,k)=sum(log2(1+s*gamma/nt),1);
 end
end
mu=squeeze(mean(C,1)); v=squeeze(var(C,1,1));
figure; plot(snrDB,mu,'LineWidth',1.7); grid on; legend(names,'Location','northwest'); xlabel('Nominal SNR (dB)'); ylabel('Mean capacity (bits/s/Hz)');
figure; tiledlayout(2,2);
showIdx=1:3:numel(snrDB); nshow=150;
for k=1:4
 nexttile; hold on;
 x=repmat(snrDB(showIdx),nshow,1); y=C(1:nshow,showIdx,k);
 scatter(x(:),y(:),12,[0.25 0.45 0.72],'filled','MarkerFaceAlpha',0.35,'MarkerEdgeAlpha',0.35,'HandleVisibility','off');
 h=plot(snrDB(showIdx),mu(showIdx,k),'o-','Color',[0.25 0.45 0.72],'LineWidth',1.8);
 legend(h,'Monte Carlo Mean','Location','northwest'); title(names{k}); xlabel('Nominal SNR (dB)'); ylabel('Instantaneous rate (bits/s/Hz)'); grid on;
end
sgtitle('Capacity distribution vs SNR | Fixed equal AoA/AoD');
for j=1:numel(pdfSNR)
 [~,i]=min(abs(snrDB-pdfSNR(j))); figure; tiledlayout(2,2);
 for k=1:4
  nexttile; x=C(:,i,k); histogram(x,40,'Normalization','pdf'); hold on;
  z=linspace(min(x),max(x),200); m=mean(x); sd=std(x,1); plot(z,exp(-.5*((z-m)/sd).^2)/(sqrt(2*pi)*sd),'r','LineWidth',1.5);
  title(sprintf('%s: mean %.2f, var %.2f',names{k},m,sd^2)); xlabel('Capacity (bits/s/Hz)'); ylabel('Probability density'); legend('Monte Carlo','Fitted Gaussian');
 end
 sgtitle(sprintf('Capacity PDF at %g dB',pdfSNR(j)));
end
figure; plot(snrDB,v,'LineWidth',1.7); grid on; legend(names,'Location','northwest'); xlabel('Nominal SNR (dB)'); ylabel('Capacity variance');
save('fixed_angles_results.mat','C','mu','v','snrDB','az','el','names');
