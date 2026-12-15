function [C,gain,ranks] = simulate_vector_mimo(p,snr_dB,rho,spread, fixedGeometry)
% Shared channel generator. SNR is nominal Pt/noise variance per Rx port.
% All configurations use the same physical channel and total Tx power.
% B=PR*PT is a provisional 3D polarization model, not a validated scatterer.
rng(p.seed,'twister');
M=p.M; N=p.N; L=p.L; T=p.trials;
nt=[M 3*M M 3*M]; nr=[N N 3*N 3*N];
Lt=kron(chol(rho.^abs((0:M-1)'-(0:M-1)),'lower'),eye(3));
Lr=kron(chol(rho.^abs((0:N-1)'-(0:N-1)),'lower'),eye(3));
C=zeros(T,numel(snr_dB),4); gain=zeros(T,4); ranks=gain;
gamma=10.^(snr_dB(:)'/10);
for t=1:T
    % Always consume identical random draws, even at zero spread.
    cr=direction(); ct=direction(); dr=randn(2,L); dt=randn(2,L);
    if t==1, cr0=cr; ct0=ct; dr0=dr; dt0=dt; end
    if fixedGeometry, cr=cr0; ct=ct0; dr=dr0; dt=dt0; end
    alpha=(randn(L,1)+1i*randn(L,1))/sqrt(2);
    H=zeros(3*N,3*M);
    for l=1:L
        ur=perturb(cr,dr(:,l),spread); ut=perturb(ct,dt(:,l),spread);
        B=(eye(3)-ur*ur.')*(eye(3)-ut*ut.');
        ar=exp(1i*2*pi*p.dRx*(0:N-1)'*ur(2));
        at=exp(1i*2*pi*p.dTx*(0:M-1)'*ut(2));
        H=H+alpha(l)/sqrt(L)*kron(ar*at',B);
    end
    H=Lr*H*Lt';
    ix=1:3:3*N; jx=1:3:3*M;
    hs={H(ix,jx),H(ix,:),H(:,jx),H};
    for k=1:4
        A=hs{k}; v=svd(A).^2;
        C(t,:,k)=sum(log2(1+v*gamma/nt(k)),1);
        gain(t,k)=norm(A,'fro')^2/(nt(k)*nr(k));
        ranks(t,k)=rank(A);
    end
end
end
function u=direction()
z=2*rand-1; a=2*pi*rand; u=[sqrt(1-z*z)*cos(a);sqrt(1-z*z)*sin(a);z];
end
function u=perturb(c,d,s)
ref=[0;0;1]; if abs(c(3))>=0.9, ref=[1;0;0]; end
e=cross(c,ref); e=e/norm(e); f=cross(c,e);
u=c+(s*pi/180)*(e*d(1)+f*d(2)); u=u/norm(u);
end
