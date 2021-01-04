  function myerr=modbihar3(nsubmax,icurve,npan)
% **************************************************
% *** Last changed 2017-05-19 by Johan Helsing     *
% *** RCIP: composed operators                     *
% *** Modified by Shidong Jiang on August 1, 2017   *
% *** based on demo11.m and bihar3b.m to solve the *
% *** first Dirichlet problems of the modified     * 
% *** biharmonic equation on a curve               *
% *** 
% *** icurve = 1: unit circle      
% *** icurve = 2: original curve with one corner   *
% ***
% *** changes:
% *** 1. multiply all kernels by 2;
% *** 2. multiply D^{-1}=[I 0; 2\kappa I] from right
% **************************************************
  close all
  format long e
  format compact
% *** User specified quantities *************
  theta=pi/2;    % corner opening angle
  % npan=14;       % number of coarse panels

  funcurve(0,0,icurve) % initialize funcurve, set the parameter icurve
  
  lambda = 1.0;
  if icurve ==1,
    ztarg=0.5+0.6i; % for unit circle case
  else
    ztarg = 0.3+0.1i; % original curve with one corner
  end
  
  uref=testfun(ztarg,lambda,icurve); % reference solution
% *******************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Poper(IP);
  PWbc=Poper(IPW);
  PbcBig=PoperBig(Pbc);
  PWbcBig=PoperBig(PWbc);
  
  sidiloc=[1;0.5;0.5;0.5;0.5;1];
  LogCloc=LogCinit(sidiloc,T,W,6,96,0);
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,kappa,w,whts,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%
% *** The M_coa^{\circ} matrix is set up ***
  LogC=LogCinit(sinterdiff,T,W,npan,np,1);
  Mcirc=wholematc3(LogC,z,zp,kappa,whts,sinterdiff,lambda,np);
  starind=[np-31:np 1:32];
  Mcirc(starind,starind)=zeros(64);
  Mcirc(starind+np,starind)=zeros(64);
  Mcirc(starind,starind+np)=zeros(64);
  Mcirc(starind+np,starind+np)=zeros(64);
%
  nsub=1:nsubmax;
  nplot=length(nsub);
  myerr=zeros(nplot,1);
  iter=zeros(nplot,1);

% construct the right hand side  
  [g, gx, gy] = testfun(z,lambda,icurve);
  gn = (gx.*imag(zp)-gy.*real(zp))./abs(zp); 
  rhs=[g; gn];  
  
  ntot = 2*np;
  RG=speye(ntot);
  for k=1:nplot
% *** recursion for the R matrix ***
    [R11,R21,R12,R22]=Rcomp(theta,lambda,T,W,PbcBig,PWbcBig,LogCloc,nsub(k),npan);
    RG(starind,starind)=R11;
    RG(starind+np,starind)=R21;
    RG(starind,starind+np)=R12;
    RG(starind+np,starind+np)=R22;
%
% *** Solving main linear system ***
    ntot = 2*np;
    [rhotilde,iter(k)]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
    disp(['GMRES iter RCIP = ',num2str(iter(k))])
%
% *** Post processing ***
    rhohat=RG*rhotilde;
    rho1 = rhohat(1:np);
    rho3 = rhohat(np+1:end);
    
    rho2 = 2*kappa.*rho1+rho3;
    
    [K1, K2] = repkernels3(ztarg,z,zp,lambda);  % u = int_\Gamma K1*rhox+K2*rhoy ds
    
    u = sum((K1.*rho1+K2.*rho2).*whts);

    myerr(k)=abs(uref-u)/abs(uref);
    myerr(myerr<eps)=eps;
    myplot(myerr,iter,nsub,k)  
  end
  [errmin,ind]=min(myerr);
  disp(['Minimal error is ',num2str(errmin), ' occurring at nsub = ', num2str(ind)])
  
  function [R11,R21,R12,R22]=Rcomp(theta,lambda,T,W,Pbc,PWbc,LogC,nsub,npan)
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
  for level=1:nsub
    [z,zp,kappa,w,whts,sidi]=zlocinit(theta,T,W,nsub,level,npan);  
    N=96;
    MK=wholematc3(LogC,z,zp,kappa,whts,sidi,lambda,N);
    MAT=eye(192)+MK;
    if level==1
      R=pinv(MAT(starL,starL));
    end
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  R11=R(1:64,1:64);
  R21=R(65:128,1:64);
  R12=R(1:64,65:128);
  R22=R(65:128,65:128);
  
  function A=SchurBana(P,PW,K,A,starL,circL)
  starS=[17:48 81:112];
  circS=[1:16 49:80 113:128];
  VA=K(circL,starL)*A;
  PTA=PW(starL,starS)'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=pinv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P(starL,starS));
  A(starS,starS)=PTA*P(starL,starS)+PTAU*DVAUIVAP;
  A(circS,circS)=DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;
  
  function [x,it]=myGMRESR(A,R,b,n,m,tol)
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
    w=A*(R*V(:,it));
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
      trueres=norm(x+A*(R*x)-b)/bnrm2;
      disp(['true residual      = ',num2str(trueres)])                  
      break
    end
  end
  
  function [c,s]=rotmat(a,b)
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

  function [z,zp,kappa,w,whts,np]=zinit(theta,sinter,sinterdiff,T,W,npan)
  np=16*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  [z,zp,zpp]=funcurve(s,theta) ;
% *** some extra precision gained from symmetry ***
  z(np/2+1:np)=conj(flipud(z(1:np/2)));
  zp(np/2+1:np)=-conj(flipud(zp(1:np/2)));
  zpp(np/2+1:np)=conj(flipud(zpp(1:np/2)));
% *************************************************
%  nz=-1i*zp./abs(zp);
  whts=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;

  function [z,zp,kappa,w,whts,sidi]=zlocinit(theta,T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  w=[flipud(w);w];
  sidi=[1;0.5;0.5;0.5;0.5;1]/denom;
  [z,zp,zpp]=funcurve(s,theta);
  z=[conj(flipud(z));z];
  zp=[-conj(flipud(zp));zp];
  zpp=[conj(flipud(zpp));zpp];
%  nz=-1i*zp./abs(zp);
  whts=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;
  
  function [z,zp,zpp]=funcurve(s,theta,icurveini)
    persistent icurve
    if nargin==3
      icurve=icurveini;
      return
    end
    if icurve == 1 % unit circle
      z=exp(2i*pi*(s-0.5)); 
      zp=2i*pi*z;
      zpp=-4*pi^2*z;
    elseif icurve == 2 % Johan's curve with one corner
      z   = sin(pi*s).*exp(1i*theta*(s-0.5));
      zp  = (pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
      zpp = (2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
        exp(1i*theta*(s-0.5));  
    end
    
  function M1=LogCinit(sinterdiff,T,W,npan,N,iper)
% *** Corrections to Logarithmic potential log(|tau-z|) ***   
% *** block-tri-diagonal output ***
% *** iper=0,1 (0 is open arc, 1 is closed contour) ***
  M1=zeros(N);
  A=ones(16);
  for k=2:16
    A(:,k)=T.*A(:,k-1);
  end
  if iper==1
    kstart=1;
    kend=npan;  
  else
    kstart=2;
    kend=npan-1;  
  end
% *** central blocks ***
  TMP=-log(abs(T(:,ones(1,16))-T(:,ones(1,16))'));
  TMP(1:17:256)=0;
  TMP=TMP+WfrakLinit(A,0,1,T)./W(:,ones(1,16))';
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    M1(myind,myind)=TMP;
  end
% *** superdiagonal blocks (targets to the left) ***
  for k=kstart:npan
    myinds=(k-1)*16+1:k*16;
    km1=mod(k-2,npan)+1;
    mi=(km1-1)*16+1:km1*16;       
    alpha=sinterdiff(km1)/sinterdiff(k);          
    [TMP,accept,na]=WfrakLinit(A,-1-alpha,alpha,T);
    mi=mi(accept);
    for nj=1:16
      M1(mi,myinds(nj))=-log(abs(T(nj)+1+(1-T(accept))*alpha));       
    end
    M1(mi,myinds)=M1(mi,myinds)+TMP./W(:,ones(1,na))';
  end
% *** subdiagonal blocks (targets to the right) ***
  for k=1:kend
    myinds=(k-1)*16+1:k*16;
    kp1=mod(k,npan)+1;
    mi=(kp1-1)*16+1:kp1*16;       
    alpha=sinterdiff(kp1)/sinterdiff(k);               
    [TMP,accept,na]=WfrakLinit(A,1+alpha,alpha,T);
    mi=mi(accept);
    for nj=1:16
      M1(mi,myinds(nj))=-log(abs(T(nj)-1-(T(accept)+1)*alpha));   
    end
    M1(mi,myinds)=M1(mi,myinds)+TMP./W(:,ones(1,na))';
  end
  if iper==1
    M1=sparse(M1);
  end

  function [WfrakL,accept,na]=WfrakLinit(A,trans,mscale,T)
% *** T is target vector, sources on canonical interval ***
  accept=1:16;
  T=trans+mscale*T;
  accept=accept(abs(T)<2);
  na=length(accept);
  p=zeros(1,17);
  Q=zeros(16,na);
  c=(1-(-1).^(1:16))./(1:16);
  for j=1:na
    jj=accept(j);
    p(1)=log(abs((1-T(jj))/(1+T(jj))));
    p111=log(abs(1-T(jj)^2));
    for k=1:16
      p(k+1)=T(jj)*p(k)+c(k);
    end
    Q(1:2:15,j)=(p111-p(2:2:16))./(1:2:15);
    Q(2:2:16,j)=(p(1)-p(3:2:17))./(2:2:16);
  end
  WfrakL=Q.'/A;

  function [IP,IPW]=IPinit(T,W)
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

  function Pbc=Poper(IP)
  Pbc=blkdiag(eye(16),IP,rot90(IP,2),eye(16));

  function Pbc=PoperBig(IP)
  Pbc=blkdiag(IP,IP);
  
  function myplot(myerr,iter,nsub,np)
  myerr(myerr<eps)=eps;  
  figure(1)
  semilogy(nsub(1:np),iter(1:np),'*')
  axis([0 100 1 100])
  title('GMRES iterations for full convergence','Interpreter','LaTeX')
  xlabel('number of subdivisions $n_{\rm sub}$','Interpreter','LaTeX')
  ylabel('number of iterations','Interpreter','LaTeX')
  axis square
  grid on  
  figure(2)
  semilogy(nsub(1:np),myerr(1:np),'*')
  axis([0 100 1e-16 1e0])
  title('Convergence of $u$ with mesh refinement','Interpreter','LaTeX')
  xlabel('number of subdivisions $n_{\rm sub}$','Interpreter','LaTeX')
  ylabel('estimated relative error in $u$','Interpreter','LaTeX')
  axis square
  grid on  
  drawnow
  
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

  % test function
  function [f, fx, fy] = testfun(ztarg,lambda,icurve)
    % the fundamental solution of the modified biharmonic equation in 2D
    if icurve == 1
        z0=-1.1; % for unit circle case
    else
        z0=-0.1+0.2i;
    end
    r1=abs(ztarg-z0);
    z=lambda*r1;

    f  = -1/2/pi/lambda^2*(log(r1)+besselk(0,z));
    fp = -1/2/pi/lambda^2*((ztarg-z0)./r1.^2-lambda*(ztarg-z0).*besselk(1,z)./r1);
    fx = real(fp);
    fy = imag(fp);
    
