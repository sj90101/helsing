  function myerr=bihar3f(nsubmax)
% **************************************************
% *** Last changed 2017-05-19 by Johan Helsing     *
% *** RCIP: composed operators                     *
% *** Modified by Shidong Jiang on July 25, 2017   *
% *** based on demo10b.m to solve the first        *
% *** Dirichlet problems of the biharmonic         * 
% *** equation on a curve with corners.            *
% *** 
% *** 
% *** The notation is now consistent with          *
% *** Shidong's note, that is, r = targ-source     * 
% *** instead of source-targ in Farkas' thesis.    *
% ***
% *** Changes:
% *** 1. multiply all kernels by 2;
% *** 2. right preconditioner is used instead of 
% ***    left preconditioner.
% *** 3. add a similarity transform when computing R_0, that is
% ***    [I 0; 0 w] from left
% ***    [I 0; 0 1/w] from right
% ***    to lower the singularity in G_{21}. 
%
% *** Change #3 doesn't quite work!!!!!! do not use this code!!!
% **************************************************
  close all
  format long e
  format compact
% *** User specified quantities *************
  theta=pi/2;    % corner opening angle
  npan=11;       % number of coarse panels
  
  ifun=2;
  xtarg=0.5;
  ytarg=0;
  uref=testfun(xtarg,ytarg,ifun); % reference solution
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
% *** The M_coa^{\circ} matrix is set up ***
  [K11, K21, K12, K22]=MKmatinit(z,zp,kappa,w,whts,np);
  Mcirc = [K11, K12; K21, K22];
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
  [g, gx, gy] = testfun(real(z),imag(z),ifun);
  gn = (gx.*imag(zp)-gy.*real(zp))./abs(zp); 
  rhs=[g; gn]; 
  
  ntot = 2*np;
  RG=speye(ntot);
  for k=1:nplot
% *** recursion for the R matrix ***
    [R11,R21,R12,R22]=Rcomp(theta,T,W,PbcBig,PWbcBig,nsub(k),npan);
    RG(starind,starind)=R11;
    RG(starind+np,starind)=R21;
    RG(starind,starind+np)=R12;
    RG(starind+np,starind+np)=R22;
%
% *** Solving main linear system ***
    [rhotilde,iter(k)]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
    disp(['GMRES iter RCIP = ',num2str(iter(k))])
%
% *** Post processing ***
    rhohat=RG*rhotilde;
    rho1 = rhohat(1:np);
    rho3 = rhohat(np+1:end);
    
    rho2 = 2*kappa.*rho1+rho3;
% *** calculate the kernels for the representation of the solution    
% ***    u = int_\Gamma K1*rho1+K2*rho2 ds    
    [K1, K2] = evalkernels(xtarg,ytarg,z,zp); 
% *** evaluate the solution    
    u = sum((K1.*rho1+K2.*rho2).*whts);

    myerr(k)=abs(uref-u)/abs(uref);
    myerr(myerr<eps)=eps;
    myplot(myerr,iter,nsub,k)  
  end
  [errmin,ind]=min(myerr);
  disp(['Minimal error is ',num2str(errmin), ' occurring at nsub = ', num2str(ind)])
  
  function [R11,R21,R12,R22]=Rcomp(theta,T,W,Pbc,PWbc,nsub,npan)
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
  for level=1:nsub
    [z,zp,kappa,w,whts]=zlocinit(theta,T,W,nsub,level,npan);  
    N=96;
    [K11, K21, K12, K22]=MKmatinit(z,zp,kappa,w,whts,N);
    MK=[K11, K12; K21, K22];
    MAT=eye(192)+MK;

    if level==1
       % make a similarity transform to try to lower the
       % the singularity of K21.
       for m=1:N
          K21(m,:) = w(m) *K21(m,:);
          K12(:,m) = 1/w(m)*K12(:,m);
       end
       TRNS = w*(1./w)';
       K22 = TRNS.*K22;
       % Finally, assemble the matrix blocks
       MK=[K11, K12; K21, K22];
       MAT=eye(192)+MK;
       R=pinv(MAT(starL,starL));
       wl = w(17:80);
       for m=1:64
          R(64+m,:) = 1/wl(m)*R(64+m,:);
          R(:,64+m) = wl(m)*R(:,64+m);
       end
       TRNS = (1./wl)*wl';
       R(65:128,65:128)=TRNS.*R(65:128,65:128);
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

  function [K11, K21, K12, K22]=MKmatinit(z,zp,kappa,w,whts,N)
  % 4 kernels for 2x2 integral equation system
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  % kernels as defined in Shidong's note
  for m=1:N
      zm=z-z(m);
      rn=(imag(zp(m))*real(zm)-real(zp(m))*imag(zm))/abs(zp(m));
      rnp=(imag(zp).*real(zm)-real(zp).*imag(zm))./abs(zp);
      rr=real(zm).^2+imag(zm).^2;
      nunup=(imag(zp)*imag(zp(m))+real(zp)*real(zp(m)))./abs(zp)/abs(zp(m));
      K11(:,m)=-whts(m)*2/pi*rn.^3./rr.^2;
      K12(:,m)=whts(m)/pi*(0.5-rn.^2./rr);
      K21(:,m)=whts(m)*2/pi*(-3*rn.^2.*nunup./rr.^2+4*rn.^3.*rnp./rr.^3);
      K22(:,m)=-whts(m)*2/pi*(rn.*nunup./rr-rn.^2.*rnp./rr.^2);
  end
  % correct diagonal terms
  K11(1:N+1:end) = 0;
  K12(1:N+1:end) = 1/(2*pi)*whts;
  K21(1:N+1:end) = -3/(2*pi)*kappa.^2.*whts; 
  K22(1:N+1:end) = 1/pi*kappa.*whts;
  % multiply by [I 0; 2Kappa I] from right so that 
  % the diagonal term is the identity matrix.
  for m=1:N
      K11(:,m)=K11(:,m)+2*kappa(m)*K12(:,m);
      K21(:,m)=K21(:,m)+2*kappa(m)*K22(:,m);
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
    x0=-1.0;
    y0=0;
    r2=(x-x0).^2+(y-y0).^2;
    f=r2.*log(r2);
    if (nargout>1)
        fx=2*(x-x0).*(log(r2)+1);
        fy=2*(y-y0).*(log(r2)+1);
    end
    end


  function [K1, K2] = evalkernels(xtarg,ytarg,z,zp)
  % convolution kernels of the potential used for the evaluation of the solution, 
  % (xtarg,ytarg) is the coordinate of the target point, z are the coordinates 
  % of source points in complex variable form, and zp are the tangent vectors
  % at the source points in complex form, w are the quadrature weights.   
    zt = xtarg+1i*ytarg;
    % compute the unit normal vector and r.
    zm = zt-z;
    rn = (imag(zp).*real(zm)-real(zp).*imag(zm))./abs(zp);

    rr=real(zm).^2+imag(zm).^2;

    K1=-2/pi*rn.^3./rr.^2;
    K2=1/pi*(0.5-rn.^2./rr);
    
  function B = myinv(A)  
  [U,S,V] = svd(A);
  s = diag(S);
  m = sum(s>10*eps*s(1));
  S = diag(1./s(1:m));
  B = V(:,1:m)*S*U(:,1:m)';
  