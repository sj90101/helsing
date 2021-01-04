  function demo17b
% **************************************************************
% *** Limit polarizability of the square                       *
% *** The solver is similar to that in:                        *
% ***  J. Helsing and K.-M. Perfekt,                           *
% ***  `On the polarizability and capacitance of the cube',    *
% ***  Appl. Comput. Harmon. Anal., {\bf 34}, 445--468 (2013). *
% *** Last changed 2018-01-28                                  *
% **************************************************************
  close all
  format long
  format compact
% *** User specified quantities ****************************
%  evec=1;                % applied electric field
%  evec=1i;               % applied electric field
  evec=(1+1i)/sqrt(2);   % applied electric field
  npan0=4;               % number of panels between corners 
  nplot=200;             % number of u-values in [-1,1]
% **********************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc =blkdiag(IP,IP);
  PWbc=blkdiag(IPW,IPW);
  PbcL =blkdiag(eye(16),IP ,IP ,eye(16));
  PWbcL=blkdiag(eye(16),IPW,IPW,eye(16));
  sinter=linspace(-2,2,4*npan0+1)';
  sinterdiff=ones(4*npan0,1)/npan0;
  [z,nz,wzp,np]=zinit(sinter,sinterdiff,T,W,4*npan0);
  cpan0=npan0*(0.5:3.5)'; 
  izone0=zeros(64,4);      
  Kcirc=MAinit0(z,nz,wzp);
  for ic=1:4
    izone0(:,ic)=(cpan0(ic)-2)*16+1:(cpan0(ic)+2)*16;
    Kcirc(izone0(:,ic),izone0(:,ic))=0;     
  end
  [zloc,nzloc,wzploc]=zlocinit(T,W);
  K0=MAinit0(zloc,nzloc,wzploc);
  g=2*real(conj(evec)*nz);
  R=speye(np);
  starL=17:80;
  circL=[1:16 81:96];
  u=linspace(-1,1,nplot)';
  alpha=zeros(nplot,1);
  beta=zeros(nplot,1);
  for k=1:nplot
    disp(' ')
%
%   *** Polarizability ***
    Li=-u(k);
    R0=Rcomp(K0,Pbc,PWbc,PbcL,PWbcL,Li,starL,circL);
    for ic=1:4
      R(izone0(:,ic),izone0(:,ic))=R0;
    end
    MAT=eye(np)+Kcirc/Li*R;
    rhs=g/Li;   
    rhohat=R*(MAT\rhs);
    zeta=real(conj(evec)*z).*abs(wzp);
    alpha(k)=rhohat.'*zeta;
    disp(['alpha = ',num2str(alpha(k),16)])
%
%   *** Asymptotic behavior of layer density ***
    lmbKcirc=K0/Li;
    lmbKcirc(starL,starL)=zeros(64);
    MAT=eye(96)+lmbKcirc;
    Cstar=PbcL(starL,:)-lmbKcirc(starL,:)*SchurBanaLs(MAT,R0,PbcL,starL,circL);
    eigCstar=eig(Cstar);
    [~,indmax]=max(abs(eigCstar));
    beta(k)=-log2(eigCstar(indmax));
    disp(['beta = ',num2str(beta(k),16)])
    myplot(u,alpha,beta,k)  
  end
  disp(['alpha(1)   = ',num2str(alpha(nplot),16)])
  disp(['analytical = ',num2str(-gamma(0.25)^4/8/pi^2,16)])
  
  function [z,nz,wzp]=zlocinit(T,W)
  w=[W/4;W/4;W/2];
  w=[flipud(w);w];
  s=[(T+1)/4;(T+3)/4;(T+3)/2];
  z=[1i*flipud(s);s];
  zp=[-1i*ones(48,1);ones(48,1)];
  nz=-[ones(48,1);1i*ones(48,1)];
  wzp=w.*zp;

  function [z,nz,wzp,np]=zinit(sinter,sinterdiff,T,W,npan)
  Ng=length(T);
  np=Ng*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*Ng+1:k*Ng;
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  z=zfunc(s);
  zp=zpfunc(s);
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;

  function zout=zfunc(s)
  np=length(s);
  zout=zeros(np,1);
  for k=1:np
    if     s(k)<-1.5
      zout(k)=-0.5-(s(k)+2)*1i;
    elseif s(k)<-0.5
      zout(k)= (s(k)+1)-0.5i;
    elseif s(k)< 0.5
      zout(k)= 0.5+s(k)*1i;
    elseif s(k)< 1.5
      zout(k)=-(s(k)-1)+0.5i;
    else
      zout(k)=-0.5-(s(k)-2)*1i;
    end
  end

  function zpout=zpfunc(s)
  np=length(s);
  zpout=zeros(np,1);
  for k=1:np
    if     s(k)<-1.5
      zpout(k)=-1i;
    elseif s(k)<-0.5
      zpout(k)= 1;
    elseif s(k)< 0.5
      zpout(k)= 1i;
    elseif s(k)< 1.5
      zpout(k)=-1;
    else
      zpout(k)=-1i;
    end
  end

  function R=Rcomp(K,Pbc,PWbc,PbcL,PWbcL,Li,starL,circL)
  lambda=1/Li;
  devi=sign(real(lambda))*1e-2i;
  MAT=eye(96)+(lambda+devi*real(lambda))*K;
  R=inv(MAT(starL,starL));
  idiv=1;
  myerr=1;
  while (myerr>10*eps) && idiv<500
    Rold=R;
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
    myerr=norm(R-Rold,'fro')/norm(R,'fro');
    idiv=idiv+1;
  end
  disp(['myerr1 = ',num2str(myerr)])
  for k=1:20
    devi=devi*0.1;
    MAT=eye(96)+(lambda+devi*real(lambda))*K;
    KICI=SchurBanaL(MAT,R,starL,circL);
    A=PWbcL'*KICI(:,starL)/R;
    B=R\(KICI(starL,:)*PbcL);
    C=SchurBana(Pbc,PWbc,MAT,R,starL,circL)-R;
    myerr=norm(C,'fro')/norm(R,'fro');
    R=R+GMRESylv(A,B,C,64,100,eps);   
  end
  disp(['myerr2 = ',num2str(myerr)])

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

  function K=SchurBanaL(K,A,starL,circL)
  VA=K(circL,starL)*A;
  AU=A*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVA=DVAUI*VA;
  K(starL,starL)=A+AU*DVAUIVA;
  K(circL,circL)=DVAUI;
  K(circL,starL)=-DVAUIVA;
  K(starL,circL)=-AU*DVAUI;

  function x=SchurBanaLs(K,A,rhs,starL,circL)
  VA=K(circL,starL)*A;
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-VA*K(starL,circL);
  x=zeros(size(rhs));
  DVAUIrhs=DVAU\rhs(circL,:);
  DVAUIVArhs=DVAU\(VA*rhs(starL,:));
  x(starL,:)=A*rhs(starL,:)+AU*DVAUIVArhs-AU*DVAUIrhs;
  x(circL,:)=DVAUIrhs-DVAUIVArhs;
  
  function M1=MAinit0(z,nz,wzp)
% *** Adjoint of double layer potential on wedge ***   
  N=length(z); 
  M1=zeros(N);
  for m=1:N
    M1(:,m)=abs(wzp(m))*real(nz./(z(m)-z));
  end
  M1(1:N+1:N^2)=0;
  M1=M1/pi;
  
  function X=GMRESylv(C,D,E,n,m,tol)
  V=zeros(n*n,m);
  H=zeros(m);
  cs=zeros(m,1);
  sn=zeros(m,1);
  bnrm2=norm(E(:));
  V(:,1)=E(:)/bnrm2;
  s=bnrm2*eye(m+1,1);
  X=zeros(n);  
  for it=1:m                                   
    it1=it+1;                                  
    X(:)=V(:,it);
    wmat=-C*X*D; 
    w=wmat(:);
    for k=1:it
      H(k,it)=V(:,k)'*w;
      w=w-H(k,it)*V(:,k);
    end
    H(it,it)=H(it,it)+1;
    wnrm2=norm(w);
    for k=1:it-1                               
      temp     = cs(k)*H(k,it)+sn(k)*H(k+1,it);
      H(k+1,it)=-sn(k)*H(k,it)+cs(k)*H(k+1,it);
      H(k,it)  = temp;
    end
    [cs(it),sn(it)]=rotmat(H(it,it),wnrm2);    
    H(it,it)= cs(it)*H(it,it)+sn(it)*wnrm2;
    s(it1)  =-sn(it)*s(it);                     
    s(it)   = cs(it)*s(it);                         
    error=abs(s(it1))/bnrm2;
    if (error<=tol)||(it==m)                   
      y=triu(H(1:it,1:it))\s(1:it);            
      X(:)=fliplr(V(:,1:it))*flipud(y);
      break
    end
    V(:,it1)=w/wnrm2;   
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

  function myplot(u,alpha,beta,np)
  figure(1)
  plot(u(1:np),real(beta(1:np)),'b.',u(1:np),imag(beta(1:np)),'r.')
  title('Asymptotic behavior of $\rho^+(\gamma)$ in corner', ...
	'Interpreter','LaTeX')
  hl=legend('$\Re\{\beta(u)\}$','$\Im\{\beta(u)\}$','Location','NorthWest');
  set(hl,'Interpreter','LaTeX','FontSize',12)
  axis([-1 1 -2.5 2.5])
  xlabel('$u$','Interpreter','LaTeX')
  grid on
  axis square
  figure(2)
  plot(u(1:np),real(alpha(1:np)),'b.',u(1:np),imag(alpha(1:np)),'r.')
  title('Limit $\alpha^+(u)$ of the unit square','Interpreter','LaTeX')
  hl=legend('$\Re\{\alpha^+(u)\}$','$\Im\{\alpha^+(u)\}$', ...
	    'Location','SouthWest');
  set(hl,'Interpreter','LaTeX','FontSize',12)
  axis([-1 1 -11 11])
  xlabel('$u$','Interpreter','latex')
  grid on
  axis square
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
