% Four controlled tests, same channel model as spread_validation.
% One figure per test, four antenna configurations; no additional validation figures.
clearvars; clc; rng(2026,'twister');
rho=0:0.025:1; snr=[5 10 15]; g=10.^(snr/10);
K=5000; nShow=1600; L=5; T=160;
names={'NN','VN','NV','VV'};
labels={'Fixed channel','Fixed geometry, random fading','Random geometry and fading','Fixed channel, LS estimation noise'};
az=[15 65 110 155 230]; el=[0 20 -25 35 -15];
u=[cosd(el).*cosd(az);cosd(el).*sind(az);sind(el)];
D=basis(u); A=(randn(L,K)+1i*randn(L,K))/sqrt(2);
H0=sum(D,3); Hf=reshape(reshape(D,36,L)*A,6,6,K);
Hr=zeros(6,6,K);
for t=1:K
 ur=randn(3,L); ur=ur./sqrt(sum(ur.^2,1)); Dr=basis(ur);
 Hr(:,:,t)=reshape(reshape(Dr,36,L)*A(:,t),6,6);
end
C=zeros(K,numel(rho),3,4,4); ref=zeros(numel(rho),3,4);
% Common random draws across correlation and SNR; independent trials.
Z=cell(1,4); F=split(H0);
for k=1:4
 [nr,nt]=size(F{k}); Z{k}=(randn(nr,nt,K)+1i*randn(nr,nt,K))/sqrt(2);
end
for q=1:numel(rho)
 R=[1 rho(q);rho(q) 1]; [U,S]=eig(R);
 W=kron(U*diag(sqrt(max(diag(S),0)))*U',eye(3));
 F=split(W*H0*W');
 for k=1:4
  ref(q,:,k)=rate(F{k},g); C(:,q,:,k,1)=repmat(reshape(ref(q,:,k),1,1,3),K,1,1);
 end
 for t=1:K
  B=split(W*Hf(:,:,t)*W'); J=split(W*Hr(:,:,t)*W');
  for k=1:4
   C(t,q,:,k,2)=reshape(rate(B{k},g),1,1,3);
   C(t,q,:,k,3)=reshape(rate(J{k},g),1,1,3);
   for s=1:3
    Hhat=F{k}+sqrt(size(F{k},2)/(T*g(s)))*Z{k}(:,:,t);
    C(t,q,s,k,4)=rate(Hhat,g(s));
   end
  end
 end
end
% Independent channel draws at densely spaced actual correlation values.
rhoScatter=linspace(0,1,nShow);
scatterC=zeros(nShow,3,4,4);
for t=1:nShow
 r=rhoScatter(t); [U,S]=eig([1 r;r 1]);
 W=kron(U*diag(sqrt(max(diag(S),0)))*U',eye(3));
 F=split(W*H0*W'); B=split(W*Hf(:,:,t)*W'); J=split(W*Hr(:,:,t)*W');
 for k=1:4
  scatterC(t,:,k,1)=rate(F{k},g);
  scatterC(t,:,k,2)=rate(B{k},g);
  scatterC(t,:,k,3)=rate(J{k},g);
  for j=1:3
   Hhat=F{k}+sqrt(size(F{k},2)/(T*g(j)))*Z{k}(:,:,t);
   scatterC(t,j,k,4)=rate(Hhat,g(j));
  end
 end
end
colors=[.65 .15 .65; .1 .25 .8; .85 .1 .1]; markers={'o','^','*'};
for p=1:4
 figure('Name',sprintf('Test %d - %s',p,labels{p}),'Color','w');
 tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
 for k=1:4
  nexttile; hold on; grid on; box on;
  ymax=max(reshape(C(:,:,:,k,:),[],1));
  for s=3:-1:1
   if p==1 || p==4, lineval=ref(:,s,k); txt='exact fixed-H rate';
   else, lineval=reshape(mean(C(:,:,s,k,p),1),[],1); txt='MC mean'; end
   plot(rho,lineval,'Color',colors(s,:),'LineWidth',1.5,'DisplayName',sprintf('%d dB (%s)',snr(s),txt));
   vals=scatterC(:,s,k,p);
   plot(rhoScatter(:),vals,'LineStyle','none','Marker',markers{s},'MarkerSize',3,'Color',colors(s,:),'DisplayName',sprintf('%d dB (simulation)',snr(s)));
  end
  title(names{k}); xlim([0 1]); ylim([0 ymax*1.03]);
  ylabel('Rate (bits/s/Hz)'); xlabel('Additional site correlation');
  legend('Location','best','FontSize',7);
 end
 heading=sprintf('Test %d: %s',p,labels{p});
 if p==4, heading=[heading ' | Plug-in estimated rate, not achievable rate']; end
 sgtitle(heading);
end
save('four_test_scatter_results.mat','C','ref','rho','snr','names','labels','rhoScatter','scatterC');
function D=basis(u)
 L=size(u,2); D=zeros(6,6,L);
 for l=1:L
  a=exp(1i*pi*(0:1)'*u(2,l)); P=eye(3)-u(:,l)*u(:,l).';
  D(:,:,l)=kron(a*a',P)/sqrt(L);
 end
end
function B=split(H)
 ix=[1 4]; B={H(ix,ix),H(ix,:),H(:,ix),H};
end
function c=rate(H,g)
 c=sum(log2(1+svd(H).^2*g/size(H,2)),1);
end
