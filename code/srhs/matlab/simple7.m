  function simple7
% *********************************************
% *** Convergence of q and L^1-norm of u_fin  *
% *** Asymptotic behaviour of f asumed known: *
% *** $f\propto 1/x^alpha$ with alpha known   *
% *** Use of limits in R_i, T_i, and K_i      *
% *********************************************
  close all
  format long
  format compact
  set(0,'DefaultAxesFontSize',12)
% *** User specified quantities ************************
  lambda=0.5;  % parameter lambda
  theta=pi/2;    % corner opening angle
  npan=10       % number of coarse panels
  alpha=0.90     % singularity exponent alpha
%  alpha=0.95     % singularity exponent alpha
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
  [R0,K0]=initializeR(theta,lambda,Pbc,PWbc,T16,W16,starS,starL,circL);
  [T0,nsubup]=initializeT(R0,theta,lambda,alpha,PWbc,T16,W16,starS, ...
			  starL,circL);
  nsubup=round(1.1*nsubup) % to be on the safe side
  RT0=R0\T0;
  [sinterfinL,sinterfindiffL,npanfinL]=panelinit(nsubup,npan);
  [zfinL,~,~,~,~,wzpfinL,~,sfinL]=zinit(theta,sinterfinL,sinterfindiffL, ...
				       T16,W16,npanfinL);
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,zpp,nz,w,wzp,np]=zinit(theta,sinter,sinterdiff,T16,W16,npan);
  nsub=[60 1:nsubup]; % reference solution taken at nsub=60 
%
  nplot=length(nsub);
  myerrq=zeros(nplot,1);
  myerrL1=zeros(nplot,1);
  myerrL1AltI=zeros(nplot,1);
  myerrL1AltII=zeros(nplot,1);
  for ik=[1:nplot]
    [sinterfin,sinterfindiff,npanfin]=panelinit(nsub(ik),npan);
    [~,~,~,~,~,wzpfin]=zinit(theta,sinterfin,sinterfindiff,T16,W16,npanfin);
%
% *** The K_coa^\circ matrix is set up ***
    Kcirc=MAinit(z,zp,zpp,nz,w,wzp,np);
    starind=[np-31:np 1:32];
    Kcirc(starind,starind)=zeros(64);
%
% *** Recursion for the R matrix ***
    R=speye(np);
    T=speye(np);  
    [R(starind,starind),T(starind,starind),Rstor,RTstor,Kstor, ...
      fibstor]=RTcomp(R0,T0,theta,lambda,alpha,T16,W16,Pbc,PWbc, ...
		      starS,starL,circL,nsub(ik),npan);
%
% *** Solving main linear system for vtilde ***
    fcoa=f(z,alpha);
    rhs=-lambda*(Kcirc*(T*fcoa));
    [vtilde,it]=myGMRESR(lambda*Kcirc,R,rhs,np,100,eps);
    disp(['GMRES iter = ',num2str(it)])
%
% ************************************************
% *** reconstruction using distinct R_i and T_i  *
% ************************************************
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
      MAT2=eye(96);
      MAT2(starL,starL)=RTstor(:,:,k);
      tmp=PbcL*gt;
      tmp2=MAT2*fibstor(:,k)+tmp;
      gt=tmp-lmbKcirc*SchurBanaLs(MAT,Rstor(:,:,k),tmp2,starL,circL);
      myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
      gfinloc(myindL)=fibstor(circL,k)+gt(circL);
      gt=gt(starL);    
    end
    gfinloc(pts2-31:pts2+32)=Rstor(:,:,1)*(fibstor(starL,1)+gt);
    gfin=[gfinloc(pts2+1:2*pts2);fcoa(33:np-32);gfinloc(1:pts2)];
%
% ******************************************************
% *** reconstruction using also asymptotic R_i and T_i *
% ******************************************************
    pts2L=16*(2+nsubup);
% *** Reconstruction of vfin on Gamma^{\star} ***
    vt=vtilde(starind);
    vfinloc=zeros(2*pts2L,1);
    for k=nsub(ik):-1:1
      kL=k+(nsubup-nsub(ik));
      lmbKcirc=lambda*Kstor(:,:,k);
      MAT=eye(96)+lmbKcirc;
      tmp=PbcL*vt;
      vt=tmp-lmbKcirc*SchurBanaLs(MAT,Rstor(:,:,k),tmp,starL,circL);
      myindL=[pts2L-(kL+2)*16+(1:16) pts2L+(kL+1)*16+(1:16)];
      vfinloc(myindL)=vt(circL);
      vt=vt(starL);
    end
    for k=0:-1:-(nsubup-nsub(ik))+1
      kL=k+(nsubup-nsub(ik));
      lmbKcirc=lambda*K0;
      MAT=eye(96)+lmbKcirc;
      tmp=PbcL*vt;
      vt=tmp-lmbKcirc*SchurBanaLs(MAT,R0,tmp,starL,circL);
      myindL=[pts2L-(kL+2)*16+(1:16) pts2L+(kL+1)*16+(1:16)];
      vfinloc(myindL)=vt(circL);
      vt=vt(starL);
    end
    vfinloc(pts2L-31:pts2L+32)=R0*vt;
    vfinAlt=[vfinloc(pts2L+1:2*pts2L);vtilde(33:np-32);vfinloc(1:pts2L)];
%
% *** Reconstruction of gfin on Gamma^{\star} ***
    gt=zeros(64,1);   % smooth part
    gfinloc=zeros(2*pts2L,1);
    for k=nsub(ik):-1:1
      kL=k+(nsubup-nsub(ik));
      lmbKcirc=lambda*Kstor(:,:,k);
      MAT=eye(96)+lmbKcirc;    
      MAT2=eye(96);
      MAT2(starL,starL)=RTstor(:,:,k);
      tmp=PbcL*gt;
      tmp2=MAT2*fibstor(:,k)+tmp;
      gt=tmp-lmbKcirc*SchurBanaLs(MAT,Rstor(:,:,k),tmp2,starL,circL);
      myindL=[pts2L-(kL+2)*16+(1:16) pts2L+(kL+1)*16+(1:16)];
      gfinloc(myindL)=fibstor(circL,k)+gt(circL);
      gt=gt(starL);    
    end
    for k=0:-1:-(nsubup-nsub(ik))+1
      kL=k+(nsubup-nsub(ik));
      fib0=fibcomp0(theta,alpha,T16,W16,nsubup,kL,npan);
      lmbKcirc=lambda*K0;
      MAT=eye(96)+lmbKcirc;    
      MAT2=eye(96);
      MAT2(starL,starL)=RT0;
      tmp=PbcL*gt;
      tmp2=MAT2*fib0+tmp;
      gt=tmp-lmbKcirc*SchurBanaLs(MAT,R0,tmp2,starL,circL);
      myindL=[pts2L-(kL+2)*16+(1:16) pts2L+(kL+1)*16+(1:16)];
      gfinloc(myindL)=fib0(circL)+gt(circL);
      gt=gt(starL);    
    end
    fib0=fibcomp0(theta,alpha,T16,W16,nsubup,1,npan);
    gfinloc(pts2L-31:pts2L+32)=R0*(fib0(starL)+gt);
    gfinAlt=[gfinloc(pts2L+1:2*pts2L);fcoa(33:np-32);gfinloc(1:pts2L)];
%
% *** Post processing ***
    ufin=vfin+gfin;
    ufinAlt=vfinAlt+gfinAlt;
    uhat=R*vtilde+T*fcoa;
%  
    q=uhat'*(real(z).*abs(wzp));
    L1norm=abs(ufin)'*abs(wzpfin);
    L1normAltI=abs(ufinAlt)'*abs(wzpfinL);
    L1normAltII=uhat'*abs(wzp);
    if ik==1
      qref=ufinAlt'*(real(zfinL).*abs(wzpfinL))
      L1ref=L1normAltI;
%      L1ref=L1normAltII;    
    else
      disp(['Number of distinct recursion steps = ',num2str(nsub(ik))])    
      q
      L1norm
      L1normAltI
      L1normAltII      
      errq=abs(qref-q)/abs(qref);
      errL1=abs(L1ref-L1norm)/abs(L1ref);
      errL1AltI=abs(L1ref-L1normAltI)/abs(L1ref);
      errL1AltII=abs(L1ref-L1normAltII)/abs(L1ref);
      myerrq(ik-1)=errq;
      myerrL1(ik-1)=errL1;
      myerrL1AltI(ik-1)=errL1AltI;
      myerrL1AltII(ik-1)=errL1AltII;
      myplot(myerrL1,myerrL1AltI,myerrL1AltII,myerrq,nsub,ik,nsubup, ...
	     sfinL,ufinAlt)
    end
  end

  function fout=f(z,alpha)
  fout=1./abs(z).^alpha;

  function [R,K]=initializeR(theta,lambda,Pbc,PWbc,T16,W16,starS,starL,circL)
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
  K(starL,starL)=zeros(64);
  
  function [T,iter]=initializeT(R,theta,lambda,alpha,PWbc,T16,W16, ...
				starS,starL,circL)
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
%
  iter=0;
  myerr=1;
  while myerr>eps
    Told=T;
    RT=R\T;
    MAT2Pfbc=RT*blkdiag(IPfL,IPfR);
    T=SchurBana(MAT2Pfbc,PWbc,MAT,R,starS,starL,circL);
    myerr=norm(T-Told,'fro')/norm(T,'fro');
    iter=iter+1;
  end

  function floc=fibcomp0(theta,alpha,T16,W16,nsub,level,npan)
  z=zlocinit(theta,T16,W16,nsub,level,npan);
  floc=f(z,alpha);
  
  function [R,T,Rstor,RTstor,Kstor,fibstor]=RTcomp(R,T,theta,lambda, ...
			alpha,T16,W16,Pbc,PWbc,starS,starL,circL,nsub,npan)
  Rstor=zeros(64,64,nsub);
  RTstor=zeros(64,64,nsub);
  Kstor=zeros(96,96,nsub);
  fibstor=zeros(96,nsub);  
  for level=1:nsub
    [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T16,W16,nsub,level,npan);
    z2=zlocinit2(theta,T16,W16,nsub,level,npan);
    floc=f(z,alpha);
    fibstor(:,level)=floc;
    floc2=f(z2,alpha);
%
    u=floc(17:48);
    v=floc2(17:32);
    IPfL=u*(v'/(v'*v));
    u=floc(49:80);
    v=floc2(33:48);
    IPfR=u*(v'/(v'*v));
%
    K=MAinit(z,zp,zpp,nz,w,wzp,96);
    MAT=eye(96)+lambda*K;
    K(starL,starL)=zeros(64);
    Kstor(:,:,level)=K;  
    Rstor(:,:,level)=R;  
    RT=R\T;
    RTstor(:,:,level)=RT;  
    MAT2Pfbc=RT*blkdiag(IPfL,IPfR);
    T=SchurBana(MAT2Pfbc,PWbc,MAT,R,starS,starL,circL);
    R=SchurBana(Pbc     ,PWbc,MAT,R,starS,starL,circL);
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
  
  function x=SchurBanaLs(K,A,rhs,starL,circL)
  VA=K(circL,starL)*A;
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-VA*K(starL,circL);
  x=zeros(size(rhs));
  DVAUIrhs=DVAU\rhs(circL);
  DVAUIVArhs=DVAU\(VA*rhs(starL));
  x(starL)=A*rhs(starL)+AU*DVAUIVArhs-AU*DVAUIrhs;
  x(circL)=DVAUIrhs-DVAUIVArhs;
  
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

  function [z,zp,zpp,nz,w,wzp]=zlocinit2(theta,T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/2+0.5;T/2+1.5]/denom;
  w=[W/2;W/2]/denom;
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

  function myplot(myerrL1,myerrL1AltI,myerrL1AltII,myerrq,nsub,k, ...
		  nsubup,sfin,ufin)
  myerrq(myerrq<eps)=eps;
  myerrL1(myerrL1<eps)=eps;
  myerrL1AltI(myerrL1AltI<eps)=eps;
  myerrL1AltII(myerrL1AltII<eps)=eps;
  figure(1)
  semilogy(nsub(2:k),myerrL1(1:k-1),'ro', ...
           nsub(2:k),myerrL1AltI(1:k-1),'gs',...
           nsub(2:k),myerrL1AltII(1:k-1),'md',...
	   nsub(2:k),myerrq(1:k-1),'b*')

  hl=legend('$||u||_{L^1}$ standard','$||u||_{L^1}$ alternative I', ...
	    '$||u||_{L^1}$ alternative II','$q$','Location','NorthEast');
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
