% CCA on the controlled vector-MIMO model; independent of capacity scripts.
clearvars; clc; rng(2026,'twister');
M=2; N=2; L=5; d=0.5; siteRho=0.5;
az=[15 65 110 155 230]; el=[0 20 -25 35 -15];
rho=0:0.01:1; snrDB=[5 10 15]; snapshots=[16 80 160];
trials=30; names={'NN','VN','NV','VV'};
D=zeros(3*N,3*M,L);
for l=1:L
 u=[cosd(el(l))*cosd(az(l));cosd(el(l))*sind(az(l));sind(el(l))];
 P=eye(3)-u*u.';
 at=exp(1i*2*pi*d*(0:M-1).'*u(2)); ar=exp(1i*2*pi*d*(0:N-1).'*u(2));
 D(:,:,l)=kron(ar*at',P)/sqrt(L);
end
T=kron(psdroot(siteRho.^abs((1:M)'-(1:M))),eye(3));
R=kron(psdroot(siteRho.^abs((1:N)'-(1:N))),eye(3));
alpha=cn(L,1); Hvv=R*reshape(reshape(D,3*N*3*M,L)*alpha,3*N,3*M)*T';
ix=1:3:3*M; iy=1:3:3*N;
H={Hvv(iy,ix),Hvv(iy,:),Hvv(:,ix),Hvv};
% Same fixed channel in both observations; SNR is mean received signal
% power per port / noise power. Scale signal, not individual snapshots.
ana=zeros(numel(rho),3,4,2); sim=zeros(trials,numel(rho),3,4,2,3);
colors=[.65 .15 .65;0 .2 .8;.85 0 0]; marks={'o','^','*'};
for c=1:4
 [nr,nt]=size(H{c});
 for s=1:3
  G=H{c}*sqrt(10^(snrDB(s)/10)*nr/norm(H{c},'fro')^2);
  Q=G*G'; A=Q+eye(nr); W=psdroot(A); B=W\Q/W;
  k0=svd(B); ev=svd(G).^2; check=ev./(1+ev);
  assert(norm(k0(1:numel(check))-check)<1e-9,'Population CCA check failed');
  for j=1:numel(rho)
   ana(j,s,c,:)=reshape(rho(j)*k0(1:2),1,1,1,2);
   for t=1:trials
    X=cn(nt,max(snapshots)); Z=cn(nt,max(snapshots));
    Y1=G*X+cn(nr,max(snapshots));
    Y2=G*(rho(j)*X+sqrt(max(0,1-rho(j)^2))*Z)+cn(nr,max(snapshots));
    for q=1:3
     K=snapshots(q); a=Y1(:,1:K); b=Y2(:,1:K);
     a=a-mean(a,2); b=b-mean(b,2);
     % Estimated signal subspaces, retain full known channel rank.
     r=rank(H{c}); [Ua,~,~]=svd(a,'econ'); [Ub,~,~]=svd(b,'econ');
     a=Ua(:,1:r)'*a; b=Ub(:,1:r)'*b;
     % QR of conjugate transposes: orthonormal sample row-space bases.
     [Qa,~]=qr(a',0); [Qb,~]=qr(b',0); kk=svd(Qa'*Qb);
     sim(t,j,s,c,:,q)=reshape(kk(1:2),1,1,1,1,2,1);
    end
   end
  end
 end
end
% Three figures, each with two rows (k1,k2) and four configurations.
for q=1:3
 figure('Color','w','Name',sprintf('MIMO CCA: %d snapshots',snapshots(q))); tiledlayout(2,4);
 for m=1:2
  for c=1:4
   nexttile; hold on; grid on; box on;
   for s=3:-1:1
    plot(rho,ana(:,s,c,m),'Color',colors(s,:),'LineWidth',1.5,'DisplayName',sprintf('%d dB (ana.)',snrDB(s)));
    % Display two actual trials per rho; all trials retained for statistics.
    xx=repmat(rho,2,1); yy=sim(1:2,:,s,c,m,q);
    plot(xx(:),yy(:),marks{s},'Color',colors(s,:),'MarkerSize',3,'LineStyle','none','DisplayName',sprintf('%d dB (sim.)',snrDB(s)));
   end
   title(sprintf('%s: k(%d)',names{c},m)); xlabel('|rho|'); ylabel(sprintf('k(%d)',m)); axis([0 1 0 1]);
   if m==1 && c==1, legend('Location','northwest','FontSize',7); end
  end
 end
end
% Statistics at nominal correlation 0.5, both canonical modes.
[~,j]=min(abs(rho-0.5)); rows=[];
for q=1:3
 for c=1:4
  for s=1:3
   for m=1:2
    z=sim(:,j,s,c,m,q); truth=ana(j,s,c,m);
    rows(end+1,:)=[q c snrDB(s) m truth mean(z) var(z) mean(z)-truth sqrt(mean((z-truth).^2))]; %#ok<SAGROW>
   end
  end
 end
end
stats=table(reshape(snapshots(rows(:,1)),[],1),reshape(names(rows(:,2)),[],1),rows(:,3),rows(:,4),rows(:,5),rows(:,6),rows(:,7),rows(:,8),rows(:,9),'VariableNames',{'Snapshots','Configuration','SNR_dB','Mode','Population','Mean','Variance','Bias','RMSE'});
disp(stats); writetable(stats,'vector_mimo_cca_statistics.csv');
save('vector_mimo_cca_results.mat','H','alpha','siteRho','rho','snrDB','snapshots','ana','sim','stats');
function X=cn(m,n)
 X=(randn(m,n)+1i*randn(m,n))/sqrt(2);
end
function S=psdroot(A)
 [U,E]=eig((A+A')/2); S=U*diag(sqrt(max(real(diag(E)),0)))*U';
end
