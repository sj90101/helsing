  function demo3
% **************************************************
% *** Solves (24) and computes q of (6)            *
% *** Schur-Banachiewicz formula used for speedup  *
% *** Last changed 2018-01-28 by Johan Helsing     *
% **************************************************
  close all
  format long
  format compact
% *** User specified quantities ***************
  nsub=100;      % number of subdivisions
  lambda=0.999;  % parameter lambda
  theta=pi/2;    % corner opening angle
  npan=10;       % number of coarse panels
  evec=1;        % a unit vector 
  qref=1.1300163213105365; % reference solution
% *********************************************

% We almost always use Ng = 16th order for each panel discretization.
  
% For on-boundary evaluation, the higher the order, the faster the convergence,
% if we ignore the issue of the ill-conditioning due to the Vandermonde matrix.
% The ill-conditioning of the Vandermonde matrix can be easily treated by replacing
% it with Legendre spectral matrices. But for Ng small such as 16, the use of
% the Vandermonde matrix is actually slightly (tiny bit) more accurate, probably
% because there is less cancellation error in its construction.

% On the other hand, the off-boundary evaluation is quite different. The kernel-split
% quadrature assumes analyticity of the associated functions, but very oftern those
% functions are only smooth along the curve and their analyticity is not easy to justify.
% So it might be better to use small Ng for off-boundary evaluation by the
% kernel-split quadrature.

% All in all, 16 seems to be a magic number that achieves the right balance
% for double precision arithmetic. One digit one order rule?
  
  T=Tinit16; % 16 Gauss-Legendre nodes on the standard interval [-1,1]
  W=Winit16; % 16 Gauss-Legendre weights on the standard interval [-1,1]

% IP is the 32x16 prolongation matrix that interpolates the function
% values at the 16 Gauss-Legendre nodes on [-1,1] to function values
% at 16 Gauss-Legendre nodes on two subpanels [-1,0] and [0,1].

% IPW is a 32x16 weighted prolongation matrix.
  [IP,IPW]=IPinit(T,W);

% Pbc is 96x64 prolongation matrix that does the interpolation from
% type c mesh to type b mesh.
  Pbc =blkdiag(eye(16),IP ,IP ,eye(16));

% PWbc is 96x64 weighted prolongation matrix.
  PWbc=blkdiag(eye(16),IPW,IPW,eye(16));
%
% *** Panels, discretization points, and weights ***

% the parameter s is on the interval [0,1]
% divide the parameter space [0,1] into npan panels of equal length.
% sinter contains the end points of these npan panels
  sinter=linspace(0,1,npan+1)';

% sinterdiff contains the length of each panel in the parameter space.  
  sinterdiff=ones(npan,1)/npan;

% curve discretization, points in R^2 are represented in complex numbers
% z - coordinates of the points on the curve
% zp - z'(s)
% zpp - z''(s)
% nz - unit normal vector at z
% w - scaled Gauss-Legendre weight at z
% wzp - w(z)* z'(s) at z
% np - total number of discretization points
%
% note: z, zp, zpp, nz, wzp are all in complex column vector form.
%
  [z,zp,zpp,nz,w,wzp,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%
% *** The K_coa^\circ matrix is set up ***

% construct the system matrix, identity matrix is NOT included 
  Kcirc=MAinit(z,zp,zpp,nz,w,wzp,np);

% 1:32 contains points on the bottom two panels near the corner
% np-31:np contains points on the top two panels near the corner

% the corner is always at the origin with paramter value s=0,
% this reduces the cancellation error since nsub may be very large,
% say, greater than 100

% starind contains nontrivial column/row indices of the preconditioner R  
  starind=[np-31:np 1:32];

% set the "bad" 64x64 block of the system matrix to zero  
  Kcirc(starind,starind)=zeros(64);
%
% *** Recursion for the R matrix ***
  R=speye(np);
% construct the nontrivial 64x64 block of the preconditioner R  
  R(starind,starind)=Rcomp(theta,lambda,T,W,Pbc,PWbc,nsub,npan);
%
% *** Solving main linear system ***

% rhs is the right-hand side function  
  rhs=2*lambda*real(conj(evec)*nz);

% Use tailor made GMRES to solver the linear system iteratively.
% Identity matrix is implicit inside the function
% the preconditioner R is separate due to its sparsity.
  [rhotilde,it]=myGMRESR(lambda*Kcirc,R,rhs,abs(wzp),np,100,eps);
  disp(['GMRES iter RCIP = ',num2str(it)])
%
% *** Post processing ***

% rhohat is a transformed unknown density that can be used to
% calculate many quantities of interest.
% smooth Gauss-Legendre quadrature can be used to calculate
% integrals when rhohat is used.
  rhohat=R*rhotilde;
  zeta=real(conj(evec)*z).*abs(wzp);
  q=rhohat'*zeta
  disp(['estimated error = ',num2str(abs(qref-q)/abs(qref))])
%
%
%
%  
  function R=Rcomp(theta,lambda,T,W,Pbc,PWbc,nsub,npan)
% forward recursion for computing the nontrivial 64x64 block
% of the preconditioner R
    
  starL=17:80; % center four panels
  circL=[1:16 81:96]; % top and bottom panels

% forward recursion, level 1 is the finest level
% level nsub goes back to four coarse panels near the corner  
  for level=1:nsub

% discretization of type b mesh at the current level
% points are always arranged in the order from the top panel
% to the bottom panel in the forward recursion
    [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T,W,nsub,level,npan);

% construction the system matrix on type b mesh at the current level
    K=MAinit(z,zp,zpp,nz,w,wzp,96);

% add the identity matrix, and scale the system matrix if necessary    
    MAT=eye(96)+lambda*K;

% at the finest level, R is obtained by simply inverting the
% "bad" part of the system matrix    
    if level==1
      R=inv(MAT(starL,starL));
    end

    MAT(starL,starL)=inv(R); % never used, could be deleted.

% use block inversion formula to carry out the forward recursion    
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
%
%
%
%  
  function A=SchurBana(P,PW,K,A,starL,circL)
% uses block inversion formula to compute the forward recursion
%
% input parameters:
% P - 96x64 prolongation matrix    
% PW - 96x64 weighted prolongation matrix
% A - 64x64 preconditioner matrix R_{i-1} at level i-1
% starL - 17:80 center four panels in type b mesh
% circL - [1:16 81:96] top and bottom panels in type b mesh
%
% output parameters:
% A - 64x64 precontidioner matrix R_{i} at level i
  starS=17:48; % center two panels in type c mesh
  circS=[1:16 49:64]; % top and bottom panels in type mesh

% the following lines should be read along with Eq. (31)
% on page 12 of the RCIP tutorial

% Using the notation in Eq. (31), we have  
% V = K(circL, starL);
% U = K(starL, circL);
% D = K(circL, circL);
% A = R_{i-1};
  
  VA=K(circL,starL)*A; % V*A
  PTA=PW(starL,starS)'*A; % P_W^T * A
  PTAU=PTA*K(starL,circL); % P_W^T * A * U
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL)); % (D-V A U)^{-1}
  DVAUIVAP=DVAUI*(VA*P(starL,starS)); % (D-V A U)^{-1} * (V A P)
  
  A(starS,starS)=PTA*P(starL,starS)+PTAU*DVAUIVAP; % (1,1) block
  A(circS,circS)=DVAUI; % (2, 2) block
  A(circS,starS)=-DVAUIVAP; % (2, 1) block
  A(starS,circS)=-PTAU*DVAUI; % (1, 2) block
%
%
%
%    
  function [x,it]=myGMRESR(A,R,b,ds,n,m,tol)
% *** GMRES with low-threshold stagnation control ***
  V=zeros(n,m+1);
  H=zeros(m);
  cs=zeros(m,1);
  sn=zeros(m,1);
  bnrm2=norm(b);
  V(:,1)=b/bnrm2;
  s=bnrm2*eye(m+1,1);
  for it=1:m                                  
    it1=it+1;                                   
    tmp=R*V(:,it);
    w=A*tmp+tmp'*ds;
    for k=1:it
      H(k,it)=V(:,k)'*w;
      w=w-H(k,it)*V(:,k);
    end
    H(it,it)=H(it,it)+1;
    wnrm2=norm(w);
    V(:,it1)=w/wnrm2;
    for k=1:it-1                                
      temp     = cs(k)*H(k,it)+sn(k)*H(k+1,it);
      H(k+1,it)=-sn(k)*H(k,it)+cs(k)*H(k+1,it);
      H(k,it)  = temp;
    end
    [cs(it),sn(it)]=rotmat(H(it,it),wnrm2);     
    H(it,it)= cs(it)*H(it,it)+sn(it)*wnrm2;
    s(it1) =-sn(it)*s(it);                      
    s(it)  = cs(it)*s(it);                         
    myerr=abs(s(it1))/bnrm2;
    if (myerr<=tol)||(it==m)                     
      disp(['predicted residual = ' num2str(myerr)])
      y=triu(H(1:it,1:it))\s(1:it);             
      x=fliplr(V(:,1:it))*flipud(y);
      tmp=R*x;
      % identity matrix is used here to calculate the residual
      trueres=norm(x+A*tmp+tmp'*ds-b)/bnrm2; 
      disp(['true residual      = ',num2str(trueres)])
      break
    end
  end
%
%
%
%  
  function [c,s]=rotmat(a,b)
% a utility function used in myGMRES    
  if  b==0
    c=1;
    s=0;
  elseif abs(b)>abs(a)
    temp=a/b;
    s=1/sqrt(1+temp^2);
    c=temp*s;
  else
    temp=b/a;
    c=1/sqrt(1+temp^2);
    s=temp*c;
  end
%
%
%
%  
  function M1=MAinit(z,zp,zpp,nz,w,wzp,N)
% *** adjoint of double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=abs(wzp(m))*real(nz./(z(m)-z));
  end
  M1(1:N+1:N^2)=-w.*imag(zpp./zp)/2;      
  M1=M1/pi;
%
%
%
%    
  function [z,zp,zpp,nz,w,wzp,np]=zinit(theta,sinter,sinterdiff,T,W,npan)
  np=16*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  z=zfunc(s,theta) ;
  zp=zpfunc(s,theta);
  zpp=zppfunc(s,theta);
% *** some extra presicion gained from symmetry ***
  z(np/2+1:np)=conj(flipud(z(1:np/2)));
  zp(np/2+1:np)=-conj(flipud(zp(1:np/2)));
  zpp(np/2+1:np)=conj(flipud(zpp(1:np/2)));
% *************************************************
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
%
%
%
%  
  function [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T,W,nsub,level,npan)
% discretization of the type b mesh at the current level
%    
% input parameters:
% theta  - the parameter for the one-corner curve
% T, W   - Gauss-Legendre nodes and weights on [-1,1]
% nsub   - the total number of dyadic refinement in the calculation
%          of the preconditioner R
% level  - the current level
% npan   - the total number of coarse panels
%    
% Note: npan should be replaced by h_{coa}, i.e., the length of the coarse
% panel (in the parameter space) near the corner
%
% output parameters:
% z,zp,zpp,nz,w,wzp - complex column vectors of length 96 containing
%                     discretization points from the top panel to the bottom panel
  denom=2^(nsub-level)*npan;

% when level=nsub, s discretizes [0,2]*h in the parameter space in type b mesh style.
% that is, s returns discretization in the parameter space for the bottom 3 panels
% in the type b mesh.
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  w=[flipud(w);w];
  z=zfunc(s,theta);

% conj(flipud(z)) produces points on the top 3 panels in type b mesh.  
  z=[conj(flipud(z));z]; 
  zp=zpfunc(s,theta);
  zp=[-conj(flipud(zp));zp];
  zpp=zppfunc(s,theta);
  zpp=[conj(flipud(zpp));zpp];
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
%
%
%
%    
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));
%
%
%
%  
  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
%
%
%
%    
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));
%
%
%
%  
  function [IP,IPW]=IPinit(T,W)
% construction of the prolongation matrix P and its weighted version PW
% using the Vandermonde matrix.
%    
% can be replace by Legendre spectral interpolation matrices if Ng is large
  A=ones(16);
  AA=ones(32,16);
  T2=[T-1;T+1]/2;
  W2=[W;W]/2;
  for k=2:16
    A(:,k)=A(:,k-1).*T;
    AA(:,k)=AA(:,k-1).*T2;   
  end
  IP=AA/A;
  IPW=IP.*(W2*(1./W)');
%
%
%
%    
  function T=Tinit16
% *** 16-point Gauss-Legendre nodes ***  
  T=zeros(16,1);
  T( 1)=-0.989400934991649932596154173450332627;
  T( 2)=-0.944575023073232576077988415534608345;
  T( 3)=-0.865631202387831743880467897712393132;
  T( 4)=-0.755404408355003033895101194847442268;
  T( 5)=-0.617876244402643748446671764048791019;
  T( 6)=-0.458016777657227386342419442983577574;
  T( 7)=-0.281603550779258913230460501460496106;
  T( 8)=-0.095012509837637440185319335424958063;
  T( 9)= 0.095012509837637440185319335424958063;
  T(10)= 0.281603550779258913230460501460496106;
  T(11)= 0.458016777657227386342419442983577574;
  T(12)= 0.617876244402643748446671764048791019;
  T(13)= 0.755404408355003033895101194847442268;
  T(14)= 0.865631202387831743880467897712393132;
  T(15)= 0.944575023073232576077988415534608345;
  T(16)= 0.989400934991649932596154173450332627;
%
%
%
%  
  function W=Winit16
% *** 16-point Gauss-Legendre weights ***  
  W=zeros(16,1); 
  W( 1)= 0.027152459411754094851780572456018104;
  W( 2)= 0.062253523938647892862843836994377694;
  W( 3)= 0.095158511682492784809925107602246226;
  W( 4)= 0.124628971255533872052476282192016420;
  W( 5)= 0.149595988816576732081501730547478549;
  W( 6)= 0.169156519395002538189312079030359962;
  W( 7)= 0.182603415044923588866763667969219939;
  W( 8)= 0.189450610455068496285396723208283105;
  W( 9)= 0.189450610455068496285396723208283105;
  W(10)= 0.182603415044923588866763667969219939;
  W(11)= 0.169156519395002538189312079030359962;
  W(12)= 0.149595988816576732081501730547478549;
  W(13)= 0.124628971255533872052476282192016420;
  W(14)= 0.095158511682492784809925107602246226;
  W(15)= 0.062253523938647892862843836994377694;
  W(16)= 0.027152459411754094851780572456018104;
