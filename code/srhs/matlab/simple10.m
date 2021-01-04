  function simple10
% **********************************************
% *** Convergence of q and L^1-norm of u_fin   *
% *** Asymptotic behaviour of f asumed known:  *
% *** $f\propto 1/x^alpha$ with alpha known    *
% *** Recursion for Tf rather than for T       *
% **********************************************
  close all
  format long
  format compact
  set(0,'DefaultAxesFontSize',12)
% *** User specified quantities ************************
  lambda=0.5;  % parameter lambda
  theta=pi/2;    % corner opening angle
  npan=10      % number of coarse panels
  nsubup=200
%  alpha=0.50
%  alpha=0.90     % singularity exponent alpha
  alpha=0.94     % singularity exponent alpha
% ******************************************************
  T16=Tinit16;
  W16=Winit16;
%
% *** Pbc and PWbc prolongation matrices ***
  [IP,IPW]=IPinit(T16,W16);
  Pbc  =blkdiag(IP ,IP );
  PWbc =blkdiag(IPW,IPW);
  PbcL =blkdiag(eye(16),Pbc ,eye(16));
  starS=17:48;
  starL=17:80;
  circL=[1:16 81:96];
%
% *** Initializers and an estimate of nsubup ***
  R0=initializeR(theta,lambda,Pbc,PWbc,T16,W16,starS,starL,circL);
  T0=initializeT(R0,theta,lambda,alpha,PWbc,T16,W16,starS,starL,circL);
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,zpp,nz,w,wzp,np]=zinit(theta,sinter,sinterdiff,T16,W16,npan);
  nsub=[60 1:nsubup]; % reference solution taken at nsub=60 
%
  nplot=length(nsub);
  myerrq=zeros(nplot,1);
  myerrqfin=zeros(nplot,1);
  myerrL1=zeros(nplot,1);
  myerrL1fin=zeros(nplot,1);
  for ik=1:nplot
    [sinterfin,sinterfindiff,npanfin]=panelinit(nsub(ik),npan);
    [zfin,~,~,~,~,wzpfin,~,sfin]=zinit(theta,sinterfin, ...
				       sinterfindiff,T16,W16,npanfin);
%
% *** The K_coa^\circ matrix is set up ***
    Kcirc=MAinit(z,zp,zpp,nz,w,wzp,np);
    starind=[np-31:np 1:32];
    Kcirc(starind,starind)=zeros(64);
%
% *** Recursion for the R matrix ***
    R=speye(np);
    [R(starind,starind),Tf,Rstor,Tfstor,Kstor,fibstor]=RTcomp(R0,T0, ...
     theta,lambda,alpha,T16,W16,Pbc,PWbc,starS,starL,circL,nsub(ik),npan);
%
% *** Solving main linear system for vtilde ***
    fcoa=f(z,alpha);
    Tfcoa=fcoa;
    Tfcoa(starind)=Tf;
    rhs=-lambda*(Kcirc*Tfcoa);
    [vtilde,it]=myGMRESR(lambda*Kcirc,R,rhs,np,100,eps);
    disp(['GMRES iter = ',num2str(it)])
%
    pts2=16*(2+nsub(ik));
% *** Reconstruction of vfin on Gamma^{\star} ***
    vt=vtilde(starind);
    vfinloc=zeros(2*pts2,1);
    for k=nsub(ik):-1:1
      lmbKcirc=lambda*Kstor(:,:,k);
      MAT=eye(96)+lmbKcirc;
      tmp=PbcL*vt;
      vt=tmp-lmbKcirc*SchurBanaLs(MAT,Rstor(:,:,k),tmp,starL,circL);
      myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
      vfinloc(myindL)=vt(circL);
      vt=vt(starL);
    end
    vfinloc(pts2-31:pts2+32)=Rstor(:,:,1)*vt;
    vfin=[vfinloc(pts2+1:2*pts2);vtilde(33:np-32);vfinloc(1:pts2)];
%
% *** Reconstruction of gfin on Gamma^{\star} ***
    gt=zeros(64,1);   % smooth part
    gfinloc=zeros(2*pts2,1);
    for k=nsub(ik):-1:1
      lmbKcirc=lambda*Kstor(:,:,k);
      MAT=eye(96)+lmbKcirc;    
      Tf=fibstor(:,k);
      Tf(starL)=Tfstor(:,k);
      tmp=PbcL*gt;
      gt=tmp-lmbKcirc*(SchurBanaLs(MAT,Rstor(:,:,k),tmp,starL,circL) ...
		      +SchurBanaLsT(MAT,Rstor(:,:,k),Tf,starL,circL));
      myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
      gfinloc(myindL)=fibstor(circL,k)+gt(circL);
      gt=gt(starL);    
    end
    gfinloc(pts2-31:pts2+32)=Tfstor(:,1)+Rstor(:,:,1)*gt;
    gfin=[gfinloc(pts2+1:2*pts2);fcoa(33:np-32);gfinloc(1:pts2)];
%
% *** Post processing ***
    ufin=vfin+gfin;
    uhat=R*vtilde+Tfcoa;
%  
    q=uhat'*(real(z).*abs(wzp));
    L1=uhat'*abs(wzp);
    qfin=ufin'*(real(zfin).*abs(wzpfin));
%    L1fin=abs(ufin)'*abs(wzpfin);
    L1fin=ufin'*abs(wzpfin);
    if ik==1
      qref=q;
      L1ref=L1;
    else
      disp(['Number of distinct recursion steps = ',num2str(nsub(ik))])    
      qref
      q
      qfin
      L1ref
      L1
      L1fin
      errq=abs(qref-q)/abs(qref);
      errqfin=abs(qref-qfin)/abs(qref);
      errL1=abs(L1ref-L1)/abs(L1ref);
      errL1fin=abs(L1ref-L1fin)/abs(L1ref);
      myerrq(ik-1)=errq;
      myerrqfin(ik-1)=errqfin;
      myerrL1(ik-1)=errL1;
      myerrL1fin(ik-1)=errL1fin;
      myplot(myerrL1,myerrL1fin,myerrq,myerrqfin,nsub,ik,nsubup,sfin,ufin)
    end
  end

  function fout=f(z,alpha)
  fout=1./abs(z).^alpha;

  function R=initializeR(theta,lambda,Pbc,PWbc,T16,W16,starS,starL,circL)
  [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T16,W16);
  K=MAinit(z,zp,zpp,nz,w,wzp,96);
  MAT=eye(96)+lambda*K;
  R=inv(MAT(starL,starL));
  iter=0;
  myerr=1;
  while myerr>eps
    Rold=R;
    R=SchurBana(Pbc,PWbc,MAT,R,starS,starL,circL);
    myerr=norm(R-Rold,'fro')/norm(R,'fro');
    iter=iter+1;
  end
  
  function T=initializeT(R,theta,lambda,alpha,PWbc,T16,W16,starS,starL,circL)
  [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T16,W16);
  z2=zlocinit02(theta,T16);
  K=MAinit(z,zp,zpp,nz,w,wzp,96);
  MAT=eye(96)+lambda*K;
  T=inv(MAT(starL,starL));
%
  floc=f(z,alpha);
  floc2=f(z2,alpha);
  u=floc(17:48);
  v=floc2(17:32);
  IPfL=u*(v'/(v'*v));
  u=floc(49:80);
  v=floc2(33:48);
  IPfR=u*(v'/(v'*v));
  Pfbc=blkdiag(IPfL,IPfR);
%
  iter=0;
  myerr=1;
  while myerr>eps
    Told=T;
    T=SchurBanaT(T*Pfbc,PWbc,MAT,R,starS,starL,circL);
    myerr=norm(T-Told,'fro')/norm(T,'fro');
    iter=iter+1;
  end
    
  function [R,Tf,Rstor,Tfstor,Kstor,fibstor]=RTcomp(R,T,theta,lambda, ...
			alpha,T16,W16,Pbc,PWbc,starS,starL,circL,nsub,npan)
  Rstor=zeros(64,64,nsub);
  Tfstor=zeros(64,nsub);
  Kstor=zeros(96,96,nsub);
  fibstor=zeros(96,nsub);  
  for level=1:nsub
    [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T16,W16,nsub,level,npan);
    floc=f(z,alpha);
    K=MAinit(z,zp,zpp,nz,w,wzp,96);
    MAT=eye(96)+lambda*K;
    K(starL,starL)=zeros(64);
    if level==1
      Tf=T*floc(starL);
    end
    Rstor(:,:,level)=R;  
    Tfstor(:,level)=Tf;
    Kstor(:,:,level)=K;  
    fibstor(:,level)=floc;
    Tf=SchurBanaTf(PWbc,MAT,R,Tf,floc,starS,starL,circL);
    R=SchurBana(Pbc,PWbc,MAT,R,starS,starL,circL);
  end

  function A=SchurBana(P,PW,K,A,starS,starL,circL)
  circS=[1:16 49:64];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)= PTA*P+PTAU*DVAUIVAP;
  A(circS,circS)= DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;

  function A=SchurBanaT(P,PW,K,A,starS,starL,circL)
  circS=[1:16 49:64];
  AU=A*K(starL,circL);
  PTAU=PW'*AU;
  DVAUI=inv(K(circL,circL)-K(circL,starL)*AU);
  DVAUIVAP=DVAUI*(K(circL,starL)*P);
  A(starS,starS)= PW'*P+PTAU*DVAUIVAP;
  A(circS,circS)= DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;

  function Tfout=SchurBanaTf(PW,K,A,Tf,f,starS,starL,circL)
  circS=[1:16 49:64];
  AU=A*K(starL,circL);
  PTAU=PW'*AU;
  DVAU=K(circL,circL)-K(circL,starL)*AU;
  DVAUIV=DVAU\K(circL,starL);
  DVAUIf=DVAU\f(circL);
  Tfout=zeros(size(Tf));
  Tfout(starS)= (PW'+PTAU*DVAUIV)*Tf-PTAU*DVAUIf;
  Tfout(circS)= DVAUIf-DVAUIV*Tf;
  
  function x=SchurBanaLs(K,A,rhs,starL,circL)
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-K(circL,starL)*AU;
  Arhs=A*rhs(starL);
  x=zeros(size(rhs));
  TMP=DVAU\(rhs(circL)-K(circL,starL)*Arhs);
  x(starL)=Arhs-AU*TMP;
  x(circL)=TMP;
  
  function x=SchurBanaLsT(K,A,rhs,starL,circL)
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-K(circL,starL)*AU;
  x=zeros(size(rhs));
  TMP=DVAU\(rhs(circL)-K(circL,starL)*rhs(starL));
  x(starL)=rhs(starL)-AU*TMP;
  x(circL)=TMP;
  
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
      y=triu(H(1:it,1:it))\s(1:it);             
      x=fliplr(V(:,1:it))*flipud(y);
      trueres=norm(x+A*(R*x)-b)/bnrm2;
      disp(['GMRES residual         = ',num2str(trueres)])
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

  function [sinter,sinterdiff,npanfin]=panelinit(nsub,npan)
  npanfin=npan+2*nsub;
  sinter=zeros(npanfin+1,1);
  sinter(1:npan+1)=linspace(0,1,npan+1);
  sinterdiff=ones(npan+2*nsub,1)/npan;
  for k=1:nsub
    sinter(3:end)=sinter(2:end-1);
    sinter(2)=(sinter(1)+sinter(2))/2;   
    sinterdiff(3:end)=sinterdiff(2:end-1);
    sinterdiff(2)=sinterdiff(1)/2;
    sinterdiff(1)=sinterdiff(1)/2;   
  end
  sinter(end-nsub:end)=1-flipud(sinter(1:nsub+1));
  sinterdiff(end-nsub-1:end)=flipud(sinterdiff(1:nsub+2));
  
  function [z,zp,zpp,nz,w,wzp,np,s]=zinit(theta,sinter,sinterdiff,T,W,npan)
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

  function [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T,W)
  s=[T/4+0.25;T/4+0.75;T/2+1.5];
  z=s*exp(-1i*theta/2);	    
  z=[conj(flipud(z));z];	    
  zp=ones(48,1)*exp(-1i*theta/2);
  zp=[-conj(flipud(zp));zp];
  zpp=zeros(48,1);
  zpp=[conj(flipud(zpp));zpp];
  w=[W/4;W/4;W/2];
  w=[flipud(w);w];
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;

  function z=zlocinit02(theta,T)
  s=[T/2+0.5;T/2+1.5];
  z=s*exp(-1i*theta/2);	    
  z=[conj(flipud(z));z];	    
  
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

  function myplot(myerrL1,myerrL1fin,myerrq,myerrqfin,nsub,k,nsubup,sfin,ufin)
  myerrL1(myerrL1<eps)=eps;
  myerrL1fin(myerrL1fin<eps)=eps;
  myerrq(myerrq<eps)=eps;
  myerrqfin(myerrqfin<eps)=eps;
  figure(1)
  semilogy(nsub(2:k),myerrL1fin(1:k-1),'ro',...
           nsub(2:k),myerrL1(1:k-1),'b*', ...	   
	   nsub(2:k),myerrqfin(1:k-1),'md', ...
	   nsub(2:k),myerrq(1:k-1),'g+')
  hl=legend('$||u||_{L^1}$ fin','$||u||_{L^1}$ coa', ...
	    '$q$ fin','$q$ coa','Location','NorthEast');
  set(hl,'interpreter','LaTeX','FontSize',12)
  axis([0 nsubup 1e-16 1e0])
  title('Convergence','Interpreter','LaTeX')
  xlabel('number of distinct recursion steps $n_{\rm sub}$', ...
	 'Interpreter','LaTeX')
  ylabel('estimated relative error','Interpreter','LaTeX')
  grid on  
  drawnow
  return
  figure(2)
  plot(sfin,ufin,'b.')
  axis([0 1 0 100])
  title('Layer density $u$','Interpreter','LaTeX')
  xlabel('boundary parameter $s$','Interpreter','LaTeX')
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
