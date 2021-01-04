  function roundoff
% **************************************************
% *** Last changed 2017-11-25 by Shidong Jiang     *
% *** RCIP: composed operators                     *
% *** based on bihar3b.m to try to identify the source
% *** of round-off errors
% ***
% *** See Rcomp for details
% **************************************************
  close all
  format long e
  format compact
% *** User specified quantities *************
  theta=pi/2;    % corner opening angle
  npan=24;       % number of coarse panels
  nsub=100;
  
  ifun=2;
  ztarg=0.3+0.1i;
  [uref,uxref,uyref]=testfun(real(ztarg),imag(ztarg),ifun); % reference solution
% *******************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Poper(IP);
  PWbc=Poper(IPW);
  PbcBig=PoperBig(Pbc);
  PWbcBig=PoperBig(PWbc);
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,kappa,w,whts,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%
% *** The M_coa^{\circ} and K_coa^{\circ} matrices are set up ***
  Mcirc=MKmatinit(z,zp,kappa,whts,np);
  starind=[np-31:np 1:32];
  Mcirc(starind,starind)=zeros(64);
  Mcirc(starind+np,starind)=zeros(64);
  Mcirc(starind,starind+np)=zeros(64);
  Mcirc(starind+np,starind+np)=zeros(64);
%
% construct the right hand side  
  [g, gx, gy] = testfun(real(z),imag(z),ifun);
  gn = (gx.*imag(zp)-gy.*real(zp))./abs(zp); 
  rhs=[2*g; 4*kappa.*g+2*gn];  
  
  ntot = 2*np;
  RG=speye(ntot);

% *** recursion for the R matrix ***
  [R11,R21,R12,R22]=Rcomp(theta,T,W,PbcBig,PWbcBig,nsub,npan);
  RG(starind,starind)=R11;
  RG(starind+np,starind)=R21;
  RG(starind,starind+np)=R12;
  RG(starind+np,starind+np)=R22;
%
% *** Solving main linear system ***
  ntot = 2*np;
  [rhotilde,iter]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
  disp(['GMRES iter RCIP = ',num2str(iter)])
%
% *** Post processing ***
  rhohat=RG*rhotilde;
  rho1 = rhohat(1:np);
  rho2 = rhohat(np+1:end);
% u  = int_\Gamma K1* rho1 + K2* rho2 ds
% uz = int_\Gamma K1z*rho1 + K2z*rho2 ds    
  [K1, K2, K1z, K2z] = evalkernels(ztarg,z,zp); 
    
  u  = whts.'*(K1.* rho1+K2.* rho2);
    
  uz = whts.'*(K1z.*rho1+K2z.*rho2); % derivative w.r.t. z=x+iy
  ux=real(uz);
  uy=imag(uz);
    
  utrue = [uref uxref uyref];
  ucomp = [u ux uy];
  norm(utrue-ucomp)./norm(utrue)

  
  function [R11,R21,R12,R22]=Rcomp(theta,T,W,Pbc,PWbc,nsub,npan)
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
  
  m31norm=zeros(nsub,1);
  m33norm=zeros(nsub,1);
  dz=zeros(nsub,1);
  dzn=zeros(nsub,1);
  r1=zeros(nsub,1);
  r2=zeros(nsub,1);
  r3=zeros(nsub,1);
  
  Ng=16;
  
  for level=1:nsub
    [z,zp,kappa,w,whts]=zlocinit(theta,T,W,nsub,level,npan);  
    nz=-1i*zp./abs(zp);
    awzp=w.*abs(zp);    
    N=96;
    MK=MKmatinit(z,zp,kappa,whts,N);
    
    ind2=1:3*Ng;
    ind1=6*Ng+(ind2);
    m31=MK(ind1,ind2);
    m33=MK(ind1,ind1);
    
%     m31(abs(m31)<1e-14)=0;
%     imagesc(abs(m31))
%     colormap(jet)
%     axis xy
%     colorbar
%     figure
% %     m33(abs(m33)<1e-14)=0;
%     imagesc(abs(m33))
%     colormap(jet)
%     axis xy
%     colorbar
%     pause
%     [y,I]=max(abs(m31));
%     [x,j]=max(y);
%     [x, I(j), j]
%     pause
    m31norm(level)=norm(MK(ind1,ind2));
    m33norm(level)=norm(MK(ind1,ind1));
    
    dz(level)=abs(z(27)-z(26));
    dzn(level)=real((z(27)-z(26))*conj(nz(26)));
    r1(level)=dzn(level)/dz(level);
    r2(level)=dzn(level)/(dz(level))^2*awzp(26);
    r3(level)=dzn(level)^2/dz(level)^4*awzp(26);
    
    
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
  
 
  format short e
  A=[dz, dzn, r1, r2, m33norm, r3, m31norm];
  flipud(A)
  disp(' ')
  disp('first column: dz=|x-y|')
  disp('second column: dzn=(x-y)\cdot \nu(y)')
  disp('third column: r1=dzn/dz')
  disp('fourth column: r2=dzn/dz^2*awzp')
  disp('fifth column: the norm of the first diagonal block of MK_{22} - proportional to r2')
  disp('sixth column: r3=dzn^2/dz^4*awzp')
  disp('seventh column: the norm of the first diagonal block of MK_{21} - proportional to r3')
  disp(' ')
  
  set(groot, 'defaultTextInterpreter','latex');
  set(groot, 'defaultLegendInterpreter','latex');
  set(groot,'DefaultAxesFontSize',18)
  
  figure(1)
  size=10;
  loglog(dz,abs(r1),'r.','MarkerSize',size)
  xlabel('$r=\|{\bf x}-{\bf y}\|$')
  ylabel('$|({\bf x}-{\bf y})\cdot \nu|/\|{\bf x}-{\bf y}\|$')
  grid on 
  print('roundoffa.eps', '-depsc');
  
  figure(2)
  semilogy(m31norm,'r.','MarkerSize',size)
  xlabel('refinement level $i$')
  ylabel('$\|{\bf M}_{i,21}^{(11)}\|$')
  grid on
  print('roundoffb.eps', '-depsc')  
  
  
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

  function MK=MKmatinit(z,zp,kappa,whts,N)
  % 4 kernels for 2x2 integral equation system
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  % original kernels as defined in Farkas' PhD thesis
  for m=1:N
      zm=z(m)-z;
      rn=(imag(zp(m))*real(zm)-real(zp(m))*imag(zm))/abs(zp(m));
      rnp=(imag(zp).*real(zm)-real(zp).*imag(zm))./abs(zp);
      rr=real(zm).^2+imag(zm).^2;
      nunup=(imag(zp)*imag(zp(m))+real(zp)*real(zp(m)))./abs(zp)/abs(zp(m));
      K11(:,m)=whts(m)/pi*rn.^3./rr.^2;
      K12(:,m)=whts(m)*(0.5/pi)*(0.5-rn.^2./rr);
      
      K21(:,m)=whts(m)/pi*(-3*rn.^2.*nunup./rr.^2+4*rn.^3.*rnp./rr.^3);
      
      %K21(:,m)=whts(m)/pi*(-3*rn.^2.*nunup./rr.^2);
      
      K22(:,m)=whts(m)/pi*(rn.*nunup./rr-rn.^2.*rnp./rr.^2);
  end
  % correct diagonal terms
  K11(1:N+1:end) = 0;
  K12(1:N+1:end) = 1/(4*pi)*whts;
  K21(1:N+1:end) = -3/(4*pi)*kappa.^2.*whts; 
  K22(1:N+1:end) = 1/(2*pi)*kappa.*whts;
  % multiply by [2I 0; 4Kappa 2I] from left so that 
  % the diagonal term is the identity matrix instead of the original 
  % matrix [0.5I 0; -Kappa 0.5I].
  for m=1:N
      K21(m,:)=4*kappa(m)*K11(m,:)+2*K21(m,:);
      K22(m,:)=4*kappa(m)*K12(m,:)+2*K22(m,:);
  end
  K11 = 2*K11;
  K12 = 2*K12;
  MK=[K11, K12; K21, K22]; % assembel the matrix blocks
  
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
  z=zfunc(s,theta) ;
  zp=zpfunc(s,theta);
  zpp=zppfunc(s,theta);
% *** some extra presicion gained from symmetry ***
  z(np/2+1:np)=conj(flipud(z(1:np/2)));
  zp(np/2+1:np)=-conj(flipud(zp(1:np/2)));
  zpp(np/2+1:np)=conj(flipud(zpp(1:np/2)));
% *************************************************
%  nz=-1i*zp./abs(zp);
  whts=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;

  function [z,zp,kappa,w,whts]=zlocinit(theta,T,W,nsub,level,npan)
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
%  nz=-1i*zp./abs(zp);
  whts=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;
  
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
  function [f, fx, fy] = testfun(x,y,ifun)

    if ifun==1
    % case 1
    f=x.^2 + y.^2 + exp(x).*cos(y);
    fx=2*x+exp(x).*cos(y);
    fy=2*y-exp(x).*sin(y);

    elseif ifun==2
    % case 2: the fundamental solution of the biharmonic equation in 2D
    x0=-0.1;
    y0=0.2;
    r2=(x-x0).^2+(y-y0).^2;
    f=r2.*log(r2);
    if (nargout>1)
        fx=2*(x-x0).*(log(r2)+1);
        fy=2*(y-y0).*(log(r2)+1);
    end
    end


  function [K1, K2, K1z, K2z] = evalkernels(zt,z,zp)
  % K1, K2 - convolution kernels of the potential 
  %          used for the evaluation of the solution
  % K1z, K2z - kernels for the evaluation of the derivative of the solution
  %            with respect to z=x+iy.
  % zt is the target point in complex form, z are the coordinates 
  % of source points in complex variable form, and zp are the tangent vectors
  % at the source points in complex form.   
    zm=z-zt;
    nz=-1i*zp./abs(zp);
    
    rn=real(conj(nz).*zm);
    rn2=rn.^2;
    rn3=rn.*rn2;
    
    rr=abs(zm).^2;
    rr2=rr.^2;
    rr3=rr.*rr2;
    
    K1=1/pi*rn3./rr2;
    K2=(0.5/pi)*(0.5-rn2./rr);
    
    K1z=1/pi*(-3*rn2.*nz./rr2+4*rn3.*zm./rr3);
    K2z=1/pi*(rn.*nz./rr-rn2.*zm./rr2);
 