  function demo11s
% ********************************************************
% *** Exterior Dirichlet problem for Helmholtz           *
% *** RCIP method and combined field integral equation   *
% *** Initial guess from fixed-point iteration           *
% *** Last changed 2020-06-05 by Johan Helsing           *
% ********************************************************
  %close all
  format long
  format compact
% *** User specified quantities **************************
  itmax=100;        % maximum number of GMRES iterations *
  theta=pi/2;       % corner opening angle               *
  nsub=60;          % number of steps in recursion       *
  zsource=0.3+0.1i; % source point                       *
  ztarg=-0.1+0.2i;  % target point                       *
% ********************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc =blkdiag(IP,IP);
  PWbc=blkdiag(IPW,IPW);
  starL=17:80;
  circL=[1:16 81:96];
  R0=initializeR(theta,Pbc,PWbc,T,W,starL,circL);
  sidiloc=[1;0.5;0.5;0.5;0.5;1];
  LogCloc=LogCinit(sidiloc,T,W,6,96,0);
  % added by shidong to test whether one needs log corrections
  % for panels on different sides of the corner.
  ind1=33:48;
  ind2=49:64;
  LogCloc(ind1,ind2)=0;
  LogClod(ind2,ind1)=0;
  
  omega=logspace(0,3,1000);
  nplot=length(omega);
  myerr=zeros(nplot,1);
  iter=zeros(nplot,1);
  for k=1:nplot
    npan=round(0.6*omega(k)+18);
    sinter=linspace(0,1,npan+1)';
    sinterdiff=ones(npan,1)/npan;
    [z,zp,zpp,w,wzp,awzp,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%
% *** The K_coa^\circ matrix is set up ***
    LogC=LogCinit(sinterdiff,T,W,npan,np,1);
    K=Koperinit(LogC,z,zp,zpp,wzp,w,omega(k),np);
    S=Soperinit(LogC,z,zp,awzp,sinterdiff,omega(k),np);
    clear LogC
    Kcirc=K-0.5i*omega(k)*S;
    clear K S
    starind=[np-31:np 1:32];
    Kcirc(starind,starind)=zeros(64);
%
% *** Recursion for the R matrix ***
    R=speye(np);
    R(starind,starind)=Rcomp(theta,omega(k),T,W,Pbc,PWbc,starL,circL,R0, ...
			     LogCloc,nsub,npan);
%
% *** Solving main linear system ***
    rhs=2*besselh(0,omega(k)*abs(zsource-z));
    [rhotilde,iter(k)]=myGMRESR(Kcirc,R,rhs,np,itmax,eps);
    clear Kcirc
%
% *** Post processing ***
    rhohat=R*rhotilde;
    tmp=omega(k)*abs(z-ztarg);
    ufield=rhohat.'*(Ktarg(tmp,ztarg,z,wzp)-0.5i*omega(k)*Starg(tmp,awzp))
    ufiref=besselh(0,omega(k)*abs(zsource-ztarg))
    myerr(k)=abs(ufiref-ufield);
    myplot(omega,myerr,iter,k)
  end    

  function R=Rcomp(theta,omega,T,W,Pbc,PWbc,starL,circL,R,LogC,nsub,npan)
  for level=1:nsub
    [z,zp,zpp,w,wzp,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan);
    K=Koperinit(LogC,z,zp,zpp,wzp,w,omega,96);
    S=Soperinit(LogC,z,zp,awzp,sidi,omega,96);
    MAT=eye(96)+K-0.5i*omega*S;
    if level == 1
        R = inv(MAT(starL,starL));
    end
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  
  function M1=MRinit(z,zp,zpp,w,wzp,N)
% *** double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=imag(wzp(m)./(z(m)-z));
  end
  M1(1:N+1:N^2)=w.*imag(zpp./zp)/2;
  M1=M1/pi;

  function S=Soperinit(LogC,z,zp,awzp,sinterdiff,omega,N)
  S=zeros(N);
  for m=1:N
    S(:,m)=1i/2*besselh(0,omega*abs(z-z(m)))*awzp(m);
  end
  myind=find(LogC);
  S(myind)=S(myind)-2*imag(S(myind)).*LogC(myind)/pi;
  tmp=1i/2-(log(omega/2)+0.5772156649015328606)/pi;
  for m=1:N
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    S(m,m)=(tmp-(LogC(m,m)+log(dsd*abs(zp(m))))/pi)*awzp(m);
  end

  function K=Koperinit(LogC,z,zp,zpp,wzp,w,omega,N)
  K=zeros(N);
  for m=1:N
    tmp=omega*abs(z-z(m));
    K(:,m)=1i/2*tmp.*besselh(1,tmp).*imag(wzp(m)./(z-z(m)));
  end
  K(1:N+1:N^2)=-imag(zpp./zp).*w/2/pi;  
  myind=find(LogC);
  K(myind)=K(myind)-2*imag(K(myind)).*LogC(myind)/pi;
  
  function u=Starg(tmp,awzp)
  u=1i/4*besselh(0,tmp).*awzp;
  
  function u=Ktarg(tmp,ztarg,z,wzp)
  u=1i/4*tmp.*besselh(1,tmp).*imag(wzp./(ztarg-z));

  function R=initializeR(theta,Pbc,PWbc,T,W,starL,circL)
  [z,zp,zpp,w,wzp]=zlocinit0(theta,T,W);
  K=-MRinit(z,zp,zpp,w,wzp,96);
  MAT=eye(96)+K;
  R=inv(MAT(starL,starL));
  iter=0;
  myerr=1;
  while myerr>eps
    Rold=R;
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
    myerr=norm(R-Rold,'fro')/norm(R,'fro');
    iter=iter+1;
  end
  disp(['Fixed point iterations = ',num2str(iter)])

  function A=SchurBana(P,PW,K,A,starL,circL)
  starS=17:48;
  circS=[1:16 49:64];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)=PTA*P+PTAU*DVAUIVAP;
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
      temp     = cs(k)*H(k,it)+conj(sn(k))*H(k+1,it);
      H(k+1,it)=-sn(k)*H(k,it)+cs(k)*H(k+1,it);
      H(k,it)  = temp;
    end
    [cs(it),sn(it)]=rotmatc(H(it,it),wnrm2);     
    H(it,it)= cs(it)*H(it,it)+conj(sn(it))*wnrm2;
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

  function [c,s]=rotmatc(a,b)
  if  a==0
    c=0;
    s=1;
  else
    temp=b/a;
    c=1/sqrt(1+abs(temp)^2);
    s=temp*c;
  end
  
  function [z,zp,zpp,w,wzp,awzp,np]=zinit(theta,sinter,sinterdiff,T,W,npan)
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
  wzp=w.*zp;
  awzp=abs(w.*zp);

  function [z,zp,zpp,w,wzp,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  w=[flipud(w);w];
  sidi=[1;0.5;0.5;0.5;0.5;1]/denom;
  z=zfunc(s,theta);
  z=[conj(flipud(z));z];
  zp=zpfunc(s,theta);
  zp=[-conj(flipud(zp));zp];
  zpp=zppfunc(s,theta);
  zpp=[conj(flipud(zpp));zpp];
  wzp=w.*zp;
  awzp=abs(w.*zp);

  function [z,zp,zpp,w,wzp]=zlocinit0(theta,T,W)
  s=[T/4+0.25;T/4+0.75;T/2+1.5];
  z=s*exp(-1i*theta/2);	    
  z=[conj(flipud(z));z];	    
  zp=ones(48,1)*exp(-1i*theta/2);
  zp=[-conj(flipud(zp));zp];
  zpp=zeros(48,1);
  zpp=[conj(flipud(zpp));zpp];
  w=[W/4;W/4;W/2];
  w=[flipud(w);w];
  wzp=w.*zp;
  
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));

  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
  
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));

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
  p=zeros(17,1);
  Q=zeros(16,na);
  c=(1-(-1).^(1:16))./(1:16);
  for j=1:na
    jj=accept(j);
    p(1)=log(abs((1-T(jj))/(1+T(jj))));
    p111=log(abs(1-T(jj)^2));
    for k=1:16
      p(k+1)=T(jj)*p(k)+c(k);
    end
    Q(1:2:15,j)=(p111-p(2:2:16))./(1:2:15)';
    Q(2:2:16,j)=(p(1)-p(3:2:17))./(2:2:16)';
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
  
  function myplot(omega,myerr,iter,np)    
  myerr(myerr<eps)=eps;
  figure(1)
  loglog(omega(1:np),iter(1:np),'*')
  axis([1 1e3 1 1e2])
  title('GMRES iterations for full convergence','Interpreter','LaTeX')
  xlabel('$\omega$','Interpreter','LaTeX')
  ylabel('number of iterations ','Interpreter','LaTeX')
  grid on  
  figure(2)
  loglog(omega(1:np),myerr(1:np),'*')
  axis([1 1e3 1e-16 1e0])
  title('Combined field integral equation','Interpreter','LaTeX')
  xlabel('$\omega$','Interpreter','LaTeX')
  ylabel('estimated error in $U(r)$','Interpreter','LaTeX')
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
  