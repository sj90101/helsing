  function simple3
% *******************************
% *** Reconstruktion of u_fin ***
% *******************************
  close all
  format long
  format compact
  set(0,'DefaultAxesFontSize',12)
% *** User specified quantities ************************
  nsub=60      % number of subdivisions/recursion steps
  lambda=0.5;  % parameter lambda
  theta=pi/2;    % corner opening angle
  npan=10;       % number of coarse panels
  qref=-1.427743785014171 % reference solution
% ******************************************************
  T16=Tinit16;
  W16=Winit16;
%
% *** Reference solution ***
% *** computed using Bremer's inner product preserving scheme ***
  disp(' ')
  ufinBremer=simple3b(nsub,lambda,theta,qref,npan);
  disp(' ')
%
% *** Pbc and PWbc prolongation matrices ***
  [IP,IPW]=IPinit(T16,W16);
  Pbc =blkdiag(eye(16),IP ,IP ,eye(16));
  PWbc=blkdiag(eye(16),IPW,IPW,eye(16));
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,zpp,nz,w,wzp,np,s]=zinit(theta,sinter,sinterdiff,T16,W16,npan);
  [sinterfin,sinterfindiff,npanfin]=panelinit(nsub,npan);
  [zfin,zpfin,zppfin,nzfin,wfin,wzpfin,npfin,sfin]=zinit(theta,sinterfin, ...
					sinterfindiff,T16,W16,npanfin);
%
% *** The K_coa^\circ matrix is set up ***
  Kcirc=MAinit(z,zp,zpp,nz,w,wzp,np);
  starind=[np-31:np 1:32];
  Kcirc(starind,starind)=zeros(64);
%
% *** Recursion for the R matrix ***
  R=speye(np);
  T=speye(np);  
  starL=17:80;
  circL=[1:16 81:96];
  [R(starind,starind),T(starind,starind),Rstor,RTstor,Kstor, ...
      fibstor]=RTcomp(theta,lambda,T16,W16,Pbc,PWbc,starL,nsub,npan);
%
% *** Solving main linear system for vtilde ***
  fcoa=log(abs(z));
  rhs=-lambda*(Kcirc*(T*fcoa));
  [vtilde,it]=myGMRESR(lambda*Kcirc,R,rhs,np,100,eps);
  disp(['GMRES iter RCIP = ',num2str(it)])
%
  pts2=16*(2+nsub);
% *** Reconstruction of vfin on Gamma^{\star} ***
  vt=vtilde(starind);
  vfinloc=zeros(2*pts2,1);
  for k=nsub:-1:1
    lmbKcirc=lambda*Kstor(:,:,k);
    lmbKcirc(starL,starL)=zeros(64);
    MAT=eye(96)+lmbKcirc;
    MAT(starL,starL)=inv(Rstor(:,:,k));
    tmp=Pbc*vt;
    vt=tmp-lmbKcirc*(MAT\tmp);
    myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
    vfinloc(myindL)=vt(circL);
    vt=vt(starL);
  end
  vfinloc(pts2-31:pts2+32)=Rstor(:,:,1)*vt;
% *** vfin globally ***
  vfin=zeros(npfin,1);
  vfin(1:pts2)=vfinloc(pts2+1:2*pts2);
  vfin(pts2+(1:np-64))=vtilde(33:np-32);
  vfin(npfin-pts2+1:npfin)=vfinloc(1:pts2);
%
% *** Reconstruction of gfin on Gamma^{\star} ***
  gt=zeros(64,1);   % smooth part
  gfinloc=zeros(2*pts2,1);
  for k=nsub:-1:1
    lmbKcirc=lambda*Kstor(:,:,k);
    lmbKcirc(starL,starL)=zeros(64);
    MAT=eye(96)+lmbKcirc;
    MAT(starL,starL)=inv(Rstor(:,:,k));
    MAT2=eye(96);
    MAT2(starL,starL)=RTstor(:,:,k);
    tmp=Pbc*gt;
    gt=tmp-lmbKcirc*(MAT\(MAT2*fibstor(:,k)))-lmbKcirc*(MAT\tmp);
    myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
    gfinloc(myindL)=fibstor(circL,k)+gt(circL);
    gt=gt(starL);    
  end
  gfinloc(pts2-31:pts2+32)=Rstor(:,:,1)*(fibstor(starL,1)+gt);
% *** gfin globally ***
  gfin=zeros(npfin,1);
  gfin(1:pts2)=gfinloc(pts2+1:2*pts2);
  gfin(pts2+(1:np-64))=fcoa(33:np-32);
  gfin(npfin-pts2+1:npfin)=gfinloc(1:pts2);
%
  ufin=vfin+gfin;
% *** Post processing ***
  vhat=R*vtilde;
  ghat=T*fcoa;
  uhat=vhat+ghat;
%  
  zeta=real(z).*abs(wzp);
  q=uhat'*zeta;
  disp(['q RCIP   =',num2str(q,16)])  
  disp(['estimated RCIP error in q   = ',num2str(abs(qref-q)/abs(qref))])
  disp(' ')
%
  L2error=sqrt((abs(ufin-ufinBremer).^2'*abs(wzpfin))...
	       /(abs(ufinBremer).^2'*abs(wzpfin)));
  disp(['L_2 mismatch in u on fine grid = ',num2str(L2error)])
  
  figure(1)
  plot(sfin,ufin,'.b')
  axis([0 1 -10 0])
  title('Layer density $u$ from RCIP','Interpreter','LaTeX')
  xlabel('boundary parameter $s$','Interpreter','LaTeX')
  axis square
  grid on  
  drawnow
  
  function [R,T,Rstor,RTstor,Kstor,fibstor]=RTcomp(theta,lambda, ...
				   T16,W16,Pbc,PWbc,starL,nsub,npan)
  Rstor=zeros(64,64,nsub);
  RTstor=zeros(64,64,nsub);
  Kstor=zeros(96,96,nsub);
  fibstor=zeros(96,nsub);  
  for level=1:nsub
    [z,zp,zpp,nz,w,wzp]=zlocinit(theta,T16,W16,nsub,level,npan);
    z2=zlocinit2(theta,T16,W16,nsub,level,npan);
    floc=log(abs(z));
    fibstor(:,level)=floc;
    floc2=log(abs(z2));
%
    u=floc(17:48);
    v=floc2(17:32);
    IPfL=u*(v'/(v'*v));
    u=floc(49:80);
    v=floc2(33:48);
    IPfR=u*(v'/(v'*v));
    Pfbc=blkdiag(eye(16),IPfL,IPfR,eye(16));
%
    K=MAinit(z,zp,zpp,nz,w,wzp,96);
    Kstor(:,:,level)=K;  
    MAT=eye(96)+lambda*K;
    if level==1
      R=inv(MAT(starL,starL));
      T=inv(MAT(starL,starL));    
    end
    Rstor(:,:,level)=R;  
%
    MAT(starL,starL)=inv(R);
    MAT2=eye(96);
    RT=R\T;
    RTstor(:,:,level)=RT;  
    MAT2(starL,starL)=RT;
%
    R=PWbc'*(MAT\Pbc);
    T=PWbc'*(MAT\MAT2)*Pfbc;
  end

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
      disp(['GMRES residual RCIP         = ',num2str(trueres)])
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
