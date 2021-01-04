  function demo3b
% *******************************************************
% *** Last changed 2017-05-19 by Johan Helsing          *
% *** Convergence with mesh refinement at corner vertex *
% *******************************************************
  close all
  format long
  format compact
% *** User specified quantities ***************
  lambda=0.999;  % parameter lambda
  theta=pi/2;    % corner opening angle
  npan=10;       % number of coarse panels
  evec=1;        % a unit vector 
  qref=1.1300163213105365; % reference solution
% *********************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Poper(IP);
  PWbc=Poper(IPW);
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,zpp,nz,w,wzp,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%
% *** The K_coa^\circ matrix is set up ***
  Kcirc=MAinit(z,zp,zpp,nz,w,wzp,np);
  starind=[np-31:np 1:32];
  Kcirc(starind,starind)=zeros(64);
%
  nsub=1:100;
  nplot=length(nsub);
  myerr=zeros(nplot,1);
  iter=zeros(nplot,1);
  R=speye(np);
  rhs=2*lambda*real(conj(evec)*nz);     
  for k=1:nplot
% *** Recursion for the R matrix ***
    R(starind,starind)=Rcomp(theta,lambda,T,W,Pbc,PWbc,nsub(k),npan);
%
% *** Solving main linear system ***
    [rhotilde,iter(k)]=myGMRESR(lambda*Kcirc,R,rhs,abs(wzp),np,100,eps);
    disp(['GMRES iter RCIP = ',num2str(iter(k))])
%
% *** Post processing ***
    rhohat=R*rhotilde;
    zeta=real(conj(evec)*z).*abs(wzp);
    q=rhohat'*zeta
    myerr(k)=abs(qref-q)/abs(qref);
    myplot(myerr,iter,nsub,k)
  end    

  function R=Rcomp(theta,lambda,T,W,Pbc,PWbc,nsub,npan)
  starL=17:80;
  circL=[1:16 81:96];
  for level=1:nsub
    [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T,W,nsub,level,npan);
    K=MAinit(z,zp,zpp,nz,w,wzp,96);
    MAT=eye(96)+lambda*K;
    if level==1
      R=inv(MAT(starL,starL));
    end
    MAT(starL,starL)=inv(R);
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  
  function A=SchurBana(P,PW,K,A,starL,circL)
  starS=17:48;
  circS=[1:16 49:64];
  VA=K(circL,starL)*A;
  PTA=PW(starL,starS)'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P(starL,starS));
  A(starS,starS)=PTA*P(starL,starS)+PTAU*DVAUIVAP;
  A(circS,circS)=DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;
  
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
      trueres=norm(x+A*tmp+tmp'*ds-b)/bnrm2;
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

  function M1=MAinit(z,zp,zpp,nz,w,wzp,N)
% *** adjoint of double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=abs(wzp(m))*real(nz./(z(m)-z));
  end
  M1(1:N+1:N^2)=-w.*imag(zpp./zp)/2;      
  M1=M1/pi;
  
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

  function [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  w=[flipud(w);w];
  z=zfunc(s,theta);
  z=[conj(flipud(z));z];
  zp=zpfunc(s,theta);
  zp=[-conj(flipud(zp));zp];
  zpp=zppfunc(s,theta);
  zpp=[conj(flipud(zpp));zpp];
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
  
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));

  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
  
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));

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
  
  function myplot(myerr,iter,nsub,np)
  myerr(myerr<eps)=eps;
  figure(1)
  semilogy(nsub(1:np),iter(1:np),'*')
  axis([0 100 1 100])
  title('GMRES iterations for full convergence','Interpreter','LaTeX')
  xlabel('number of subdivisions $n_{\rm sub}$','Interpreter','LaTeX')
  ylabel('number of iterations ','Interpreter','LaTeX')
  axis square
  grid on  
  figure(2)
  semilogy(nsub(1:np),myerr(1:np),'*')
  axis([0 100 1e-16 1e0])
  title('Convergence of $q$ with mesh refinement','Interpreter','LaTeX')
  xlabel('number of subdivisions $n_{\rm sub}$','Interpreter','LaTeX')
  ylabel('estimated relative error in $q$','Interpreter','LaTeX')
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
