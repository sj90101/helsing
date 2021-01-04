  function myerr=bihar3g(nsubmax)
% **************************************************
% *** Last changed 2017-05-19 by Johan Helsing     *
% *** RCIP: composed operators                     *
% *** Modified by Shidong Jiang on 08/17, 2017   *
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
%
% *** On 08/17/2017
% *** 3. change the interaction at the small scale
% *** to try to stabilize the recursion
% **************************************************
%  close all
  format long e
  format compact
% *** User specified quantities *************
  theta=0.7*pi/2;    % corner opening angle
  npan=20;       % number of coarse panels
  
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
  [z,nz,kappa,w,whts,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%
% *** The M_coa^{\circ} matrix is set up ***
  Mcirc=MKmatinit(z,nz,kappa,whts,np);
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
  gn = gx.*real(nz)+gy.*imag(nz); 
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
    ntot = 2*np;
    [rhotilde,iter(k)]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
    disp(['GMRES iter RCIP = ',num2str(iter(k))])
%
% *** Post processing ***
    rhohat=RG*rhotilde;
    rho1 = rhohat(1:np);
    rho3 = rhohat(np+1:end);
    
    rho2 = 2*kappa.*rho1+rho3;
    
    [K1, K2] = evalkernels(xtarg,ytarg,z,nz); % u = int_\Gamma K1*rho1+K2*rho2 ds
    
    u = sum((K1.*rho1+K2.*rho2).*whts);

    myerr(k)=abs(uref-u)/abs(uref);
    myerr(myerr<eps)=eps;
    myplot(myerr,iter,nsub,k)  
  end
  [errmin,ind]=min(myerr);
  disp(['Minimal error is ',num2str(errmin), ' occurring at nsub = ', num2str(ind)])
%
%
%
  function Mi=myinv(M)
% *** equation (9) in Henderson & Searle ***
  np=length(M)/2;
  A=M(1:np,1:np);
  U=M(1:np,np+1:2*np);
  V=M(np+1:2*np,1:np);
  D=M(np+1:2*np,np+1:2*np);  
  Mi=[inv(A-U/D*V) -A\U/(D-V/A*U);
      -D\V/(A-U/D*V) inv(D-V/A*U)];

  function x=mylins(M,b)
% *** equation (9) in Henderson & Searle ***
  np=length(M)/2;
  b1=b(1:np,:);
  b2=b(np+1:2*np,:);
  A=M(1:np,1:np);
  U=M(1:np,np+1:2*np);
  V=M(np+1:2*np,1:np);
  D=M(np+1:2*np,np+1:2*np);  
  x=[  (A-U/D*V)\b1-A\(U*((D-V/A*U)\b2));
     -D\(V*((A-U/D*V)\b1))+(D-V/A*U)\b2];
%
%
%
  function [R11,R21,R12,R22]=Rcomp(theta,T,W,Pbc,PWbc,nsub,npan)
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
  
  nsubasym=40;
  if nsub>nsubasym
    A=ones(48);
    
    M11=[2*A A; A 2*A];
    M22=M11;

    M12=2*ones(96);
    M21=[2*A 0.5*A; 0.5*A 2*A];
    
    M=[M11 M12; M21 M22];
    M(1:193:end)=1;
  end
  
  for level=1:nsub
    N=96;
    iref=0;  
    if nsub-level>nsubasym,
      [z,nz,kappa,w,whts]=zlocinit(theta,T,W,level+nsubasym,level,npan);  
      MK=MKmatinit2(z,nz,kappa,whts,N,level+nsubasym,level,npan,iref);
      MAT=eye(192)+MK;
      MAT=MAT./M.^(nsub-level-nsubasym);
    else
      [z,nz,kappa,w,whts]=zlocinit(theta,T,W,nsub,level,npan);  
      MK=MKmatinit2(z,nz,kappa,whts,N,nsub,level,npan,iref);
      MAT=eye(192)+MK;
    end
    
    if level==1
      R=pinv(MAT(starL,starL));
%       iter=0;
%       myerr=1;
% %      for k=1:1000
%       while myerr>2*eps && iter<5
% 	    Rold=R;
% 	    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);  
%         myerr=norm(R-Rold,'fro')/norm(R,'fro');        
% 	    iter=iter+1;
%       end
% 
%       disp(['Initializer iter = ',num2str(iter)])
%       disp(['Initializer convergence = ',num2str(myerr)])          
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

  function MK=MKmatinit(z,nz,kappa,whts,N)
  % 4 kernels for 2x2 integral equation system
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  % kernels as defined in Shidong's note
  for m=1:N
      zm=z-z(m);
      rn=real(conj(nz(m))*zm);
      rnp=real(conj(nz).*zm);
      rr=real(zm).^2+imag(zm).^2;
      nunup=real(conj(nz(m)).*nz);      
      K11(:,m)=-rn.^3./rr.^2;
      K12(:,m)=0.25-0.5*rn.^2./rr;
      K21(:,m)=-3*rn.^2.*nunup./rr.^2+4*rn.^3.*rnp./rr.^3;
      K22(:,m)=-rn.*nunup./rr+rn.^2.*rnp./rr.^2;
  end
  % correct diagonal terms
  K11(1:N+1:end) = 0;
  K12(1:N+1:end) = 0.25;
  K21(1:N+1:end) = -3/4*kappa.^2; 
  K22(1:N+1:end) = 0.5*kappa;
  % multiply by [I 0; 2Kappa I] from right so that 
  % the diagonal term is the identity matrix.
  for m=1:N
      K11(:,m)=K11(:,m)+2*kappa(m)*K12(:,m);
      K21(:,m)=K21(:,m)+2*kappa(m)*K22(:,m);
  end
  MK=[K11, K12; K21, K22]; % assemble the matrix blocks
  % multiply by the weights  
  W=whts(:,ones(1,N)).';
  W=repmat(W,2,2);
  MK=MK.*W;
  MK=2/pi*MK;
  
  function [z,nz,kappa,w,whts,np]=zinit(theta,sinter,sinterdiff,T,W,npan)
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
  whts=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;

  function [z,nz,kappa,w,whts]=zlocinit(theta,T,W,nsub,level,npan)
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
  figure(3)
  semilogy(nsub(1:np),iter(1:np),'*')
  axis([0 100 1 100])
  title('GMRES iterations for full convergence','Interpreter','LaTeX')
  xlabel('number of subdivisions $n_{\rm sub}$','Interpreter','LaTeX')
  ylabel('number of iterations','Interpreter','LaTeX')
  axis square
  grid on  
  figure(4)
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


  function [K1, K2] = evalkernels(xtarg,ytarg,z,nz)
  % convolution kernels of the potential used for the evaluation of the solution, 
  % (xtarg,ytarg) is the coordinate of the target point, z are the coordinates 
  % of source points in complex variable form, and zp are the tangent vectors
  % at the source points in complex form, w are the quadrature weights.   
    zt = xtarg+1i*ytarg;
    % compute the unit normal vector and r.
    zm = zt-z;
    rn = real(conj(nz).*zm);

    rr=real(zm).^2+imag(zm).^2;

    K1=-2/pi*rn.^3./rr.^2;
    K2=1/pi*(0.5-rn.^2./rr);
 %
 %
 %
   function MK=MKmatinit2(z,nz,kappa,whts,N,nsub,level,npan0,iref)
  % 4 kernels for 2x2 integral equation system
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  
  denom=2^(nsub-level)*npan0*2^iref;
  panlen=1/denom;
  
  % kernels as defined in Shidong's note
  for m=1:N
      zm=z-z(m);
      rn=real(conj(nz(m))*zm);
      rnp=real(conj(nz).*zm);
      rr=real(zm).^2+imag(zm).^2;
      nunup=real(conj(nz(m)).*nz);
      K11(:,m)=-rn.^3./rr.^2;
      K12(:,m)=0.25-0.5*rn.^2./rr;
      K21(:,m)=-3*rn.^2.*nunup./rr.^2+4*rn.^3.*rnp./rr.^3;
      K22(:,m)=-rn.*nunup./rr+rn.^2.*rnp./rr.^2;
  end
  % correct diagonal terms
  K11(1:N+1:end) = 0;
  K12(1:N+1:end) = 0.25;
  K21(1:N+1:end) = -3/4*kappa.^2; 
  K22(1:N+1:end) = 0.5*kappa;
  
  % small panel limit
  if panlen<1e-8,
      K11(1:N/2,1:N/2)=0;
      K11(N/2+1:N,N/2+1:N)=0;
      K12(1:N/2,1:N/2)=0.25;
      K12(N/2+1:N,N/2+1:N)=0.25;
  end
  
  if panlen<1e-10,
      K21(1:N/2,1:N/2)=-3/4*repmat(kappa(1:N/2)'.^2,N/2,1);
      K21(N/2+1:N,N/2+1:N)=-3/4*repmat(kappa(N/2+1:N)'.^2,N/2,1);
  end
  
  if panlen<1e-13,
      K22(1:N/2,1:N/2)=0.5*repmat(kappa(1:N/2)',N/2,1);
      K22(N/2+1:N,N/2+1:N)=0.5*repmat(kappa(N/2+1:N)',N/2,1);
  end
  % multiply by [I 0; 2Kappa I] from right so that 
  % the diagonal term is the identity matrix.
  for m=1:N
      K11(:,m)=K11(:,m)+2*kappa(m)*K12(:,m);
      K21(:,m)=K21(:,m)+2*kappa(m)*K22(:,m);
  end
  MK=[K11, K12; K21, K22]; % assemble the matrix blocks
  % multiply by the weights  
  W=whts(:,ones(1,N)).';
  W=repmat(W,2,2);
  MK=MK.*W;
  MK=2/pi*MK;
%
%
%
  