% Four controlled tests versus SNR. Same channel model and random seed
% as vector_mimo_four_tests_dense.m; correlation held at 0.5.
clearvars; clc; rng(2026,'twister');
K=5000; L=5; T=160; rho=0.5; snrDB=-5:3:19;
g=10.^(snrDB/10); ns=numel(g);
names={'NN','VN','NV','VV'};
labels={'Fixed channel','Fixed geometry, random fading', ...
    'Random geometry and fading','Fixed channel, LS estimation noise'};
az=[15 65 110 155 230]; el=[0 20 -25 35 -15];
u=[cosd(el).*cosd(az);cosd(el).*sind(az);sind(el)];
D=basis(u); A=(randn(L,K)+1i*randn(L,K))/sqrt(2);
H0=sum(D,3); Hf=reshape(reshape(D,36,L)*A,6,6,K);
Hr=zeros(6,6,K);
for t=1:K
    ur=randn(3,L); ur=ur./sqrt(sum(ur.^2,1));
    Dr=basis(ur);
    Hr(:,:,t)=reshape(reshape(Dr,36,L)*A(:,t),6,6);
end
[U,S]=eig([1 rho;rho 1]);
W=kron(U*diag(sqrt(max(diag(S),0)))*U',eye(3));
F=split(W*H0*W'); F0=split(H0);
Z=cell(1,4); C=zeros(K,ns,4,4); ref=zeros(ns,4);
for k=1:4
    [nr,nt]=size(F0{k});
    Z{k}=(randn(nr,nt,K)+1i*randn(nr,nt,K))/sqrt(2);
    ref(:,k)=rate(F{k},g).';
    C(:,:,k,1)=repmat(ref(:,k).',K,1);
end
for t=1:K
    B=split(W*Hf(:,:,t)*W'); J=split(W*Hr(:,:,t)*W');
    for k=1:4
        C(t,:,k,2)=rate(B{k},g);
        C(t,:,k,3)=rate(J{k},g);
        for s=1:ns
            Hhat=F{k}+sqrt(size(F{k},2)/(T*g(s)))*Z{k}(:,:,t);
            C(t,s,k,4)=rate(Hhat,g(s));
        end
    end
end
% Use same displayed trials and identical y limits for each configuration.
idx=randperm(K,100); blue=[0.18 0.42 0.68];
x=repmat(snrDB,numel(idx),1);
for p=1:4
    figure('Color','w','Name',sprintf('SNR distribution - Test %d',p));
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    for k=1:4
        nexttile; hold on; grid on; box on;
        y=C(idx,:,k,p);
        scatter(x(:),y(:),16,blue,'filled','MarkerFaceAlpha',0.45, ...
            'MarkerEdgeAlpha',0.45,'HandleVisibility','off');
        h=plot(snrDB,mean(C(:,:,k,p),1),'-o','Color',blue, ...
            'MarkerFaceColor',blue,'LineWidth',2,'MarkerSize',6);
        if p==4
            h2=plot(snrDB,ref(:,k),'--k','LineWidth',1.2);
            legend([h h2],{'Estimated rate mean','Exact fixed-H rate'},'Location','northwest');
            ylabel('Plug-in estimated rate (bits/s/Hz)');
        else
            legend(h,'Monte Carlo Mean','Location','northwest');
            ylabel('Instantaneous rate (bits/s/Hz)');
        end
        title(names{k}); xlabel('Nominal SNR (dB)'); xlim([-6 20]);
        vals=C(:,:,k,:); ylim([0 1.03*max(vals(:))]);
    end
    sgtitle(sprintf('Test %d: %s | correlation = %.2f',p,labels{p},rho));
end
% Numerical comparison at highest SNR; no extra figures.
fprintf('\nRate standard deviation at %g dB (bits/s/Hz)\n',snrDB(end));
for p=1:4
    fprintf('Test %d: ',p);
    for k=1:4
        fprintf('%s=%.4f  ',names{k},std(C(:,end,k,p)));
    end
    fprintf('\n');
end
save('four_test_snr_results.mat','C','ref','rho','snrDB','names','labels','K','T');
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
