  function logsolver
% ********************************************************
% *** test (I+K) sigma = f                               *
% *** K = log|x-y| or abs(x-y) on [0,1]                              *
% *** Based on demo11 by Johan Helsing                   *
% *** Last changed 2020-12-30 by Shidong Jiang           *
% ********************************************************
  close all
  format long
  format compact
% *** User specified quantities **************************
  itmax=100;        % maximum number of GMRES iterations *
  nsub=38;          % number of steps in recursion       *
% ********************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc =blkdiag(IP);
  PWbc=blkdiag(IPW);

  starL=1:32;
  circL=33:48;
  
  iftestlog=0;
  iftestabs=1;
  sidiloc=[0.5;0.5;1];
  if iftestlog
    LogCloc=LogCinit(sidiloc,T,W,3,48,0);
  end
  if iftestabs
    AbsCloc=AbsCinit(T);
  end
  
  nplot=20;
  myerr=zeros(nplot,1);
  iter=zeros(nplot,1);
  for k=1:nplot
    npan=10+k;
    sinter=linspace(0,1,npan+1)';
    sinterdiff=ones(npan,1)/npan;
    [z,zp,w,wzp,awzp,np]=zinit(sinter,sinterdiff,T,W,npan);
%
% *** The K_coa^\circ matrix is set up ***
    if iftestlog
        LogC=LogCinit(sinterdiff,T,W,npan,np,0);
        S=Logoperinit(LogC,z,zp,awzp,sinterdiff,np);
        clear LogC
    end
    
    if iftestabs
        AbsC=AbsCinit(T);
        S=Absoperinit(AbsC,z,zp,awzp,sinterdiff,np);
        clear AbsC
    end
    
    Kcirc=S;
    clear S
    starl=1:32;
    starr=np-31:np;
    Kcirc(starl,starl)=zeros(32);
    Kcirc(starr,starr)=zeros(32);
%
% *** Recursion for the R matrix ***
    R=speye(np);
    if iftestlog
        R(starl,starl)=Rcomp(T,W,Pbc,PWbc,starL,circL, ...
			     LogCloc,nsub,npan);
    elseif iftestabs
        R(starl,starl)=Rcomp(T,W,Pbc,PWbc,starL,circL, ...
			     AbsCloc,nsub,npan);
    end
    
    R(starr,starr)=rot90(R(starl,starl),2);
%
% *** Solving main linear system ***
    rhs=z;
    [rhotilde,iter(k)]=myGMRESR(Kcirc,R,rhs,np,itmax,eps);
    clear Kcirc
%
% *** Post processing ***
    rhohat=R*rhotilde;
    myerr(k)=awzp'*rhohat;
  end    
  abs(myerr(1:end-1)-myerr(end))/myerr(end)
  myerr(end)

  
  function R=Rcomp(T,W,Pbc,PWbc,starL,circL,LogC,nsub,npan)
  for level=1:nsub
    [z,zp,w,wzp,awzp,sidi]=zlocinit(T,W,nsub,level,npan);
    %S=Logoperinit(LogC,z,zp,awzp,sidi,48);
    
    S=Absoperinit(LogC,z,zp,awzp,sidi,48);
    
    MAT=eye(48)+S;
    if level == 1
        R=inv(MAT(starL,starL));
    end
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  
  function S=Logoperinit(LogC,z,zp,awzp,sinterdiff,N)
  S=zeros(N);
  for m=1:N
    S(:,m)=log(abs(z-z(m)))*awzp(m);
  end
  myind=find(LogC);
  W=awzp(:,ones(1,N))';
  S(myind)=S(myind)+LogC(myind).*W(myind);
  for m=1:N
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    S(m,m)=( LogC(m,m)+log( dsd*abs( zp(m) ) ) )*awzp(m);
  end

  function S=Absoperinit(AbsC,z,zp,awzp,sinterdiff,N)
  S=zeros(N);
  MS=zeros(N);
  for m=1:N
    MS(:,m)=(z-z(m)).^2;
    S(:,m)=MS(:,m).*abs(z-z(m))*awzp(m);
  end
  npan=N/16;
  for k=1:npan
      ind=(k-1)*16+1:k*16;
      scale=(sinterdiff(k)/2)^2;
      S(ind,ind)=MS(ind,ind).*AbsC*scale;
  end
  
  function A=SchurBana(P,PW,K,A,starL,circL)
  starS=1:16;
  circS=17:32;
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
  
  function [z,zp,w,wzp,awzp,np]=zinit(sinter,sinterdiff,T,W,npan)
  np=16*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  z=zfunc(s) ;
  zp=zpfunc(s);
  
  wzp=w.*zp;
  awzp=abs(w.*zp);

  function [z,zp,w,wzp,awzp,sidi]=zlocinit(T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  sidi=[0.5;0.5;1]/denom;
  z=zfunc(s);
  zp=zpfunc(s);
  
  wzp=w.*zp;
  awzp=abs(w.*zp);
  
  function zout=zfunc(s)
  zout=s;

  function zpout=zpfunc(s)
  zpout=ones(size(s));
  
  function M1=AbsCinit(T)
% *** Corrections to absolute singularity |x-y| ***   
% *** block-diagonal output ***
  M1=zeros(16);
  A=ones(16);
  for k=2:16
    A(:,k)=T.*A(:,k-1);
  end
% *** diagonal blocks ***
  fint=zeros(16); % f(i,j)=\int_{-1}^1 |x_i-y| y^{j-1}dy
  for j=1:16
    fint(:,j)=2/(j*(j+1))*T.^(j+1)+(1-(-1)^j)/(j+1)-(1+(-1)^j)*T/j;
  end
  M1=fint/A;
  %TMP=TMP./W(:,ones(1,16))';
  %TMP=TMP-abs(T(:,ones(1,16))-T(:,ones(1,16))');
  
  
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
