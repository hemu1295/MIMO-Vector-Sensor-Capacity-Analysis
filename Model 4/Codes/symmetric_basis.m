function [D,geom]=symmetric_basis(M,N,L,dTx,dRx,randomGeometry,spread)
% Coordinates in wavelengths. Horizontal propagation z, array axis y.
% Scalar antenna is x polarized (perpendicular to drawing plane).
% L paths per link: one direct, L-1 symmetric reflected paths.
% Equal unsigned angles relative to link axis, NOT equal global vectors.
if nargin<7, spread=20; end
sep=20; tx=[zeros(1,M);dTx*((0:M-1)-(M-1)/2);zeros(1,M)];
rx=[zeros(1,N);dRx*((0:N-1)-(N-1)/2);sep*ones(1,N)];
D=zeros(3*N,3*M,L*M*N); geom=zeros(L*M*N,8); q=0;
for m=1:M
 for n=1:N
  t=tx(:,m); r=rx(:,n); v=r-t; len=norm(v); e=v/len;
  b=[0;e(3);-e(2)]; b=b/norm(b); f=cross(e,b);
  for l=1:L
   q=q+1;
   if l==1, s=(t+r)/2;
   else
    theta=min(75,5+spread*(l-1)/max(L-1,1));
    phi=2*pi*(l-2)/max(L-1,1)+0.35*(m-n);
    if randomGeometry, theta=5+(min(75,5+2*spread)-5)*rand; phi=2*pi*rand; end
    s=(t+r)/2+len/2*tand(theta)*(cos(phi)*b+sin(phi)*f);
   end
   ut=(s-t)/norm(s-t); ur=(r-s)/norm(r-s);
   ad=acosd(max(-1,min(1,dot(ut,e)))); aa=acosd(max(-1,min(1,dot(ur,e))));
   assert(abs(ad-aa)<1e-5,'Symmetry check failed');
   % Provisional isotropic scatterer transverse projection model.
   B=(eye(3)-ur*ur.')*(eye(3)-ut*ut.');
   path=norm(s-t)+norm(r-s);
   D(3*n-2:3*n,3*m-2:3*m,q)=B*exp(-1i*2*pi*path)/sqrt(L);
   geom(q,:)=[m n l s.' ad aa];
  end
 end
end
end
