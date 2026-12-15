% Standalone controlled vector-sensor MIMO statistical experiment.
% Does not read or overwrite previous research scripts or MAT files.
clear; clc; close all;
rng(2026,'twister');
M=2; N=2; L=5; d=0.5;
rho=0:0.01:1; snrDB=[5 10 15]; gamma=10.^(snrDB/10);
Kref=10000; Kscatter=8; Kdist=5000;
% Set to 160 for finite-sample mean capacity (not instantaneous capacity).
Kavg=1;
rhoDist=0.5; showBound=false;
names={'NN','VN','NV','VV'}; nt=[M 3*M M 3*M];
ix=1:3:3*M; iy=1:3:3*N;
% Fixed plane-wave directions; azimuth/elevation in degrees.
% Common departure/arrival direction is a simplified transverse-field benchmark.
az=[15 65 110 155 230]; el=[0 20 -25 35 -15];
D=zeros(3*N,3*M,L);
for l=1:L
    u=[cosd(el(l))*cosd(az(l)); cosd(el(l))*sind(az(l)); sind(el(l))];
    P=eye(3)-u*u.';
    at=exp(1i*2*pi*d*(0:M-1).'*u(2));
    ar=exp(1i*2*pi*d*(0:N-1).'*u(2));
    D(:,:,l)=kron(ar*at',P)/sqrt(L);
end
% Independent reference and empirical random path coefficients, CN(0,1).
% Reuse reference draws across rho to reduce numerical curve jitter.
Aref=(randn(L,Kref)+1i*randn(L,Kref))/sqrt(2);
mu=zeros(numel(rho),3,4); ub=mu; refSE=mu;
points=zeros(Kscatter,numel(rho),3,4); dist=zeros(Kdist,3,4);
for j=1:numel(rho)
    r=rho(j);
    Rt=r.^abs((1:M)'-(1:M)); Rr=r.^abs((1:N)'-(1:N));
    T=kron(psdroot(Rt),eye(3)); R=kron(psdroot(Rr),eye(3));
    F=D;
    for l=1:L, F(:,:,l)=R*D(:,:,l)*T'; end
    B={F(iy,ix,:),F(iy,:,:),F(:,ix,:),F};
    A=(randn(L,Kscatter*Kavg)+1i*randn(L,Kscatter*Kavg))/sqrt(2);
    for k=1:4
        V=rates(B{k},Aref,gamma,nt(k));
        mu(j,:,k)=mean(V,1); refSE(j,:,k)=std(V,0,1)/sqrt(Kref);
        W=rates(B{k},A,gamma,nt(k));
        points(:,j,:,k)=reshape(mean(reshape(W,Kavg,Kscatter,3),1),Kscatter,1,3);
        % Exact second moment E[HH^H]; Jensen upper bound on mean rate.
        Q=zeros(size(B{k},1));
        for l=1:L, Q=Q+B{k}(:,:,l)*B{k}(:,:,l)'; end
        e=max(real(eig((Q+Q')/2)),0);
        ub(j,:,k)=sum(log2(1+e*gamma/nt(k)),1);
        if abs(r-rhoDist)<1e-10
            Ad=(randn(L,Kdist*Kavg)+1i*randn(L,Kdist*Kavg))/sqrt(2);
            Wd=rates(B{k},Ad,gamma,nt(k));
            dist(:,:,k)=reshape(mean(reshape(Wd,Kavg,Kdist,3),1),Kdist,3);
            fprintf('%s at rho=%.2f\n',names{k},r);
            fprintf('SNR dB    mean       variance    std       predicted variance\n');
            disp([snrDB.' mean(dist(:,:,k),1).' var(dist(:,:,k),0,1).' std(dist(:,:,k),0,1).' (var(V,0,1)/Kavg).']);
        end
    end
    if mod(j-1,10)==0, fprintf('rho %.2f completed\n',r); end
end
fprintf('Largest reference mean minus Jensen bound: %.6g (MC error possible)\n',max(mu(:)-ub(:)));
colors=[.65 .15 .65; 0 .2 .8; .85 0 0]; marks={'o','^','*'};
if Kavg==1, yl='Instantaneous rate (bits/s/Hz)'; else, yl=sprintf('Mean rate over %d channels (bits/s/Hz)',Kavg); end
figure('Color','w','Name','Capacity spread vs correlation');
tiledlayout(2,2,'TileSpacing','compact');
for k=1:4
    nexttile; hold on; box on; grid on;
    h=gobjects(1,6); labels=cell(1,6);
    for s=3:-1:1
        x=repmat(rho,Kscatter,1); y=points(:,:,s,k);
        h(2*s)=plot(x(:),y(:),marks{s},'Color',colors(s,:),'MarkerSize',3,'LineStyle','none');
        h(2*s-1)=plot(rho,mu(:,s,k),'Color',colors(s,:),'LineWidth',1.8);
        labels{2*s-1}=sprintf('%d dB (reference mean)',snrDB(s));
        labels{2*s}=sprintf('%d dB (simulation)',snrDB(s));
        if showBound, plot(rho,ub(:,s,k),'--','Color',colors(s,:),'HandleVisibility','off'); end
    end
    title(names{k}); xlabel('Additional site correlation'); ylabel(yl); xlim([0 1]);
    legend(h([5 6 3 4 1 2]),labels([5 6 3 4 1 2]),'Location','best','FontSize',7);
end
figure('Color','w','Name','Capacity distributions');
tiledlayout(2,2,'TileSpacing','compact');
for k=1:4
    nexttile; hold on; box on; grid on;
    edges=linspace(min(reshape(dist(:,:,k),[],1)),max(reshape(dist(:,:,k),[],1))+eps,41);
    for s=1:3
        histogram(dist(:,s,k),edges,'Normalization','pdf','DisplayStyle','stairs','EdgeColor',colors(s,:),'LineWidth',1.6,'DisplayName',sprintf('%d dB, var=%.3g',snrDB(s),var(dist(:,s,k))));
    end
    title(sprintf('%s, correlation=%.1f',names{k},rhoDist)); xlabel(yl); ylabel('Probability density'); legend('Location','best');
end
save('controlled_capacity_statistics.mat','rho','snrDB','mu','ub','refSE','points','dist','Kavg','rhoDist','az','el','nt');
function S=psdroot(R)
    [U,E]=eig((R+R')/2); S=U*diag(sqrt(max(real(diag(E)),0)))*U';
end
function C=rates(B,A,gamma,nt)
    [nr,nc,L]=size(B); H=reshape(B,nr*nc,L)*A;
    C=zeros(size(A,2),numel(gamma));
    for t=1:size(A,2)
        e=svd(reshape(H(:,t),nr,nc)).^2;
        C(t,:)=sum(log2(1+e*gamma/nt),1);
    end
end
