  function demo17c
% **************************************************************
% *** Limit polarizability of the square                       *
% *** Illustration of oscillating solution in corner           *
% **************************************************************
  close all
  format long
  format compact
% *** User specified quantities *******************************
  evec=(1+1i)/sqrt(2);   % applied electric field
  npan0=4;               % number of panels between corners 
  u=-0.25                % u-value in Figure 30(b)
  nsub=100               % number of levels in resonstruction  
% *************************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  PbcL=Poper(IP);
  PWbcL=Poper(IPW);  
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
%
% *** Polarizability ***
  Li=-u;
  R0=Rcomp(K0,Pbc,PWbc,PbcL,PWbcL,Li,starL,circL);
  for ic=1:4
    R(izone0(:,ic),izone0(:,ic))=R0;
  end
  MAT=eye(np)+Kcirc/Li*R;
  rhs=g/Li;   
  rhotilde=(MAT\rhs);
  rhohat=R*rhotilde;
  zeta=real(conj(evec)*z).*abs(wzp);
  alpha=rhohat.'*zeta;
  disp(['alpha = ',num2str(alpha,16)])
%
% *** Asymptotic behavior of layer density ***
  lmbKcirc=K0/Li;
  lmbKcirc(starL,starL)=zeros(64);
  MAT=eye(96)+lmbKcirc;
  MAT(starL,starL)=inv(R0);
  Cstar=PbcL(starL,:)-lmbKcirc(starL,:)*(MAT\PbcL);
  eigCstar=eig(Cstar);
  [~,indmax]=max(abs(eigCstar));
  beta=-log2(eigCstar(indmax));
  disp(['beta = ',num2str(beta,16)])
%
% *** Reconstruction of layer density in first corner ***
  rhot=rhotilde(izone0(:,1));
  pts2=16*(nsub+2);
  rhofinloc=zeros(2*pts2,1);
  for k=nsub:-1:1
    tmp=PbcL*rhot;
    rhot=tmp-lmbKcirc*(MAT\tmp);
    myind=[pts2-(2+k)*16+(1:16) pts2+(k+1)*16+(1:16)];
    rhofinloc(myind)=rhot(circL);
    rhot=rhot(starL);
  end
  rhofinloc(pts2-31:pts2+32)=R0*rhot;
%
% *** Construction of local fine mesh to the right of a corner ***
  sfinloc2=sinit(T,npan0,nsub);
%
% *** Showing absolute values of real and imaginary parts of rho ***
  rhofinloc2=rhofinloc(pts2+1:2*pts2);
  figure(1)
  loglog(sfinloc2,abs(real(rhofinloc2)),'b', ...
	 sfinloc2,abs(imag(rhofinloc2)),'r')
  title('Reconstruction of $\rho$ to the right of first corner', ...
	'Interpreter','LaTeX')
  grid on
  xlabel('distance to corner','Interpreter','LaTeX')
  axis([1e-30 1 1 1e30])
  hl=legend('$|\Re\{\rho\}|$','$|\Im\{\rho\}|$','Location','SouthWest');
  set(hl,'Interpreter','LaTeX','FontSize',12)
%
% *** Showing phase angle of rho ***
  figure(2)
  semilogx(sfinloc2,angle(rhofinloc2),'b.')
  title('Phase angle for $\rho$','Interpreter','LaTeX')
  grid on
  xlabel('distance to corner','Interpreter','LaTeX')
  axis([1e-30 1 -pi pi])
  
  function s=sinit(T,npan0,nsub)
  sinter=(0:2)'/npan0;
  sinterdiff=ones(2,1)/npan0;
  for k=1:nsub
    sinter=[sinter(1); sinter(2)/2;sinter(2:end)];
    sinterdiff=[sinterdiff(1)/2; sinterdiff(1)/2; sinterdiff(2:end)];
  end
  npan=2+nsub;
  Ng=length(T);
  np=Ng*npan;
  s=zeros(np,1);
  for k=1:npan
    myind=(k-1)*Ng+1:k*Ng;
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
  end
  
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

  function Pbc=Pbcinit(IP)
  Pbc=blkdiag(IP,rot90(IP,2));
  
  function Pbc=Poper(IP)
  Pbc=blkdiag(eye(16),IP,rot90(IP,2),eye(16));
  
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
