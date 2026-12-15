%% Numerical validation against Ge et al. (2002), no extra figures.
% Paper uses E|h|^2=2. Here reproduce rank-one exact PDFs via moments.
rng(2026,'twister'); T=5000;
for dims=[1 1;1 8;8 1]'
 nt=dims(1); nr=dims(2); m=nt*nr;
 for db=[1 10]
  rho=10^(db/10); a=2*rho/nt;
  H=randn(T,m)+1i*randn(T,m);
  c=log2(1+rho/nt*sum(abs(H).^2,2));
  % Sum of m independent unit exponentials: Gamma(m,1).
  pdf=@(z) exp((m-1).*log(max(z,realmin))-z-gammaln(m));
  f=@(z) log2(1+a*z);
  mu=integral(@(z) f(z).*pdf(z),0,Inf);
  v=integral(@(z) (f(z)-mu).^2.*pdf(z),0,Inf);
  se=std(c)/sqrt(T);
  fprintf('Nt=%d Nr=%d SNR=%g: mean MC %.4f theory %.4f; variance MC %.4f theory %.4f; mean error/SE %.2f\n',nt,nr,db,mean(c),mu,var(c),v,(mean(c)-mu)/se);
 end
end
% Independent deterministic check: SVD vs log determinant.
H=randn(6,2)+1i*randn(6,2); rho=10;
a=sum(log2(1+rho/2*svd(H).^2)); b=log2(real(det(eye(6)+rho/2*(H*H'))));
assert(abs(a-b)<1e-10); disp('SVD/log-det identity passed.');
