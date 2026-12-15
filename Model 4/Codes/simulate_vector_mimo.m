function [C,gain,ranks] = simulate_vector_mimo(p,snr_dB,rho,spread,fixedGeometry)
% Same total Tx power; white noise; symmetric per-link geometry.
rng(p.seed,'twister'); M=p.M; N=p.N; L=p.L; K=p.trials;
assert(rho>=0 && rho<=1);
T=kron(root(rho.^abs((0:M-1)'-(0:M-1))),eye(3));
R=kron(root(rho.^abs((0:N-1)'-(0:N-1))),eye(3));
D=symmetric_basis(M,N,L,p.dTx,p.dRx,false,spread);
P=size(D,3); A=(randn(P,K)+1i*randn(P,K))/sqrt(2);
C=zeros(K,numel(snr_dB),4); gain=zeros(K,4); ranks=gain;
g=10.^(snr_dB(:)'/10); ix=1:3:3*N; jx=1:3:3*M;
for t=1:K
 if ~fixedGeometry, D=symmetric_basis(M,N,L,p.dTx,p.dRx,true,spread); end
 H=R*reshape(reshape(D,3*N*3*M,P)*A(:,t),3*N,3*M)*T';
 hs={H(ix,jx),H(ix,:),H(:,jx),H};
 for k=1:4
  h=hs{k}; [nr,nt]=size(h);
  C(t,:,k)=sum(log2(1+svd(h).^2*g/nt),1);
  gain(t,k)=norm(h,'fro')^2/(nt*nr); ranks(t,k)=rank(h);
 end
end
end
function W=root(R)
[U,S]=eig((R+R')/2); W=U*diag(sqrt(max(real(diag(S)),0)))*U';
end
