  function figure34
% **************************************************
% *** experiments with myinv                       *
% *** Dirichlet problems of the biharmonic         * 
% *** equation on a curve with corners             *
% *** refined coarse mesh and field evaluation     *
% *** simplifications in Ktarg and KtargClose      *
% **************************************************
  close all
  format longE
  format compact
  warning('off')
% *** User specified quantities ********************
  ifun=2;        % Shidong's case number
  theta=pi/2;    % corner opening angle
  npan0=24;      % number of un-refined coarse panels
  iref=0;        % coarse mesh refinement towards corner vertex
  nsub=20;       % number of RCIP subdivisions
  dlim1=1;       % closeness parameter for 16-point quadrature
  ngr=300;       % field evaluation at ngr^2 points
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain
% **************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  Pbc2=blkdiag(Pbc,Pbc);
  PWbc2=blkdiag(PWbc,PWbc);
%
% *** Panels, points, and weights ***
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  [z,zp,nz,wzp,kappa,awzp,zinter,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
  ntot=2*np;
  [xg,yg,zg,ngrtot]=targinit(xylim,ngr);
% *** The M_coa^{\circ} and K_coa^{\circ} matrices are set up ***
  Mcirc=MKmatinit(z,nz,kappa,awzp,np);
  starind=[np-31:np 1:32 2*np-31:2*np np+1:np+32];
  Mcirc(starind,starind)=zeros(128);
%  
% *** Recursion for the R matrix ***
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
  prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub);
  nse=nsub-prema+1;
  [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc2,PWbc2,nsub,prema,nse,npan0, ...
			      iref,starL,circL);

  function Ai=myinv(A)
  np=length(A)/2;
  A11=A(1:np,1:np);
  A12=A(1:np,np+1:2*np);
  A21=A(np+1:2*np,1:np);
  A22=A(np+1:2*np,np+1:2*np);  
  k12=norm(A12);
  k21=norm(A21);
  if k21/k12 > 1/eps
    Ai=[inv(A11) zeros(np);-A22\A21/A11 inv(A22)];
  else
    Ai=inv(A);
  end
  
 
  function K1=K1targ(zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=real((f1a./zm.^2+0.5./zm).*wzp/1i);

  function K1=K1targClose(CauC,HypC,zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=K1targ(zm,nz,wzp)+real(f1a.*HypC)+0.5*real(CauC);

  function K2=K2targ(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);    
  K2=f2.*real(wzp./zm/1i);
  
  function K2=K2targClose(CauC,zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2=K2targ(zm,nz,wzp)+f2.*real(CauC);
  
  function K1z=K1ztarg(zm,nz,wzp)
  f1=0.5*real(conj(nz).*zm).*nz;
  K1z=conj(2*f1.*wzp./zm.^3/1i+0.5*wzp./zm.^2/1i) ...
      -0.5*nz.*real(nz.*wzp./zm.^2/1i);
  
  function K1z=K1ztargClose(HypC,SupC,zm,nz,wzp)
  f1=0.5*real(conj(nz).*zm).*nz;
  K1z=K1ztarg(zm,nz,wzp)+conj(2*f1.*SupC+0.5*HypC)-0.5*nz.*real(nz.*HypC);
  
  function K2z=K2ztarg(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2z=conj(f2.*wzp./zm.^2/1i)+0.5*nz.*real(wzp./zm/1i);
  
  function K2z=K2ztargClose(CauC,HypC,zm,nz,wzp)  
  f2=-0.5*real(conj(nz).*zm);
  K2z=K2ztarg(zm,nz,wzp)+conj(f2.*HypC)+0.5*nz.*real(CauC);
  
  function fieldplot(u,uz,z,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=u((k-1)*ngr+(1:ngr));
  end
  figure(2)
  imagesc(xg,yg,F1);      
  colormap(jet)
  axis xy
  colorbar
  hold on
  np=length(z)/2;
  xy=1.1*xylim;
  zext=[xy(1);0;z(1:np);1;xy(2);xy(2)+1i*xy(3);xy(1)+1i*xy(3);xy(1)];
  fill(real(zext),imag(zext),'w','EdgeColor','w')  
  zext=[xy(2);1;z(np+1:2*np);0;xy(1);xy(1)+1i*xy(4);xy(2)+1i*xy(4);xy(2)];
  fill(real(zext),imag(zext),'w','EdgeColor','w')  
  title('Field $u({\bf x})$','Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
%
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=abs(uz((k-1)*ngr+(1:ngr)));
  end
  figure(3)
  imagesc(xg,yg,F1);      
  colormap(jet)
  axis xy
  colorbar
  hold on
  np=length(z)/2;
  xy=1.1*xylim;
  zext=[xy(1);0;z(1:np);1;xy(2);xy(2)+1i*xy(3);xy(1)+1i*xy(3);xy(1)];
  fill(real(zext),imag(zext),'w','EdgeColor','w')  
  zext=[xy(2);1;z(np+1:2*np);0;xy(1);xy(1)+1i*xy(4);xy(2)+1i*xy(4);xy(2)];
  fill(real(zext),imag(zext),'w','EdgeColor','w')  
  title('Field $|\nabla u({\bf x})|$','Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  drawnow


  function [xg,yg,zg,ngrtot]=targinit(xylim,ngr)
  xg=linspace(xylim(1),xylim(2),ngr);
  yg=linspace(xylim(3),xylim(4),ngr);
  ngrtot=ngr^2;
  zg=zeros(ngrtot,1);
  for k=1:ngr
    zg((k-1)*ngr+(1:ngr))=xg(k)+1i*yg;
  end
  
  function [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc,PWbc,nsub,prema,nse, ...
				 npan0,iref,starL,circL)
  Rstor=zeros(128,128,nse);
  Kstor=zeros(192,192,nse);
  set(groot, 'defaultTextInterpreter','latex');
  set(groot, 'defaultLegendInterpreter','latex');
  set(groot,'DefaultAxesFontSize',16)
  size=10;
  smax=zeros(nsub,1);
  smin=zeros(nsub,1);
  m11n=zeros(nsub,1);
  m12n=zeros(nsub,1);
  m21n=zeros(nsub,1);
  m22n=zeros(nsub,1);
  
  for level=1:nsub
    [z,nz,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref);  
    MK=MKmatinit(z,nz,kappa,awzp,96);
    if level >= prema
      Kstor(:,:,level-prema+1)=MK;
      Rstor(:,:,level-prema+1)=R;
    end
    MAT=eye(192)+MK;
    m11=MAT(1:96,1:96);
    m12=MAT(1:96,97:192);
    m21=MAT(97:192,1:96);
    m22=MAT(97:192,97:192);
    m11n(level)=norm(m11);
    m12n(level)=norm(m12);
    m21n(level)=norm(m21);
    m22n(level)=norm(m22);
    
    if level==1
      TMP=MAT(starL,starL);
      R=myinv(TMP);       
    end
    s=svd(MAT);   
    
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);

    if level==1
      figure(1)
      semilogy(s,'r.')
      xlabel('$n$')
      ylabel('$\sigma_{n}\left({\bf M}_1\right)$')
      print('fig3a.eps', '-depsc')
    end
    smax(level)=max(s);
    smin(level)=min(s);   
  end
  figure(2)
  semilogy(smax,'r.','MarkerSize',size)
  xlabel('$i$')
  ylabel('$\sigma_{\rm max}\left({\bf M}_i\right)$')
  print('fig3b.eps', '-depsc')
  figure(3)
  semilogy(smin,'r.','MarkerSize',size)
  xlabel('$i$')
  ylabel('$\sigma_{\rm min}\left({\bf M}_i\right)$')
  print('fig3c.eps', '-depsc')
  
  figure(4)
  plot(m11n,'r.','MarkerSize',size)
  hold on
  plot(m22n,'b.','MarkerSize',size)
  xlabel('$i$')
  legend('$\|{\bf M}_{i,11}\|_2$','$\|{\bf M}_{i,22}\|_2$','Location','northwest')
  axis([0 21 1.3 1.8])
  print('fig4a.eps', '-depsc')
  
  figure(5)
  semilogy(m12n,'r.','MarkerSize',size)
  xlabel('$i$')
  ylabel('$\|{\bf M}_{i,12}\|_2$')
  print('fig4b.eps', '-depsc')
  
  figure(6)
  semilogy(m21n,'r.','MarkerSize',size)
  xlabel('$i$')
  ylabel('$\|{\bf M}_{i,21}\|_2$')  
  print('fig4c.eps', '-depsc')
  
  function A=SchurBana(P,PW,K,A,starL,circL)
  starS=[17:48 81:112];
  circS=[1:16 49:80 113:128];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=myinv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)=PTA*P+PTAU*DVAUIVAP;
  A(circS,circS)=DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;


  function MK=MKmatinit(z,nz,kappa,awzp,N)
% *** 4 kernels for 2x2 integral equation system ***
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  for m=1:N
    zm=z(m)-z;
    cmp1=conj(zm)./zm;
%    
    K11(:,m)= 0.25*real(nz(m)*(3+nz(m)^2*cmp1)./zm) ...
	     -0.5*kappa(m)*real(nz(m).^2.*cmp1);	      
    K12(:,m)=-0.25*real(nz(m).^2.*cmp1);
    K21(:,m)= 0.25*real(nz(m)*(nz-nz(m)^2*(conj(nz)-2*nz.*cmp1))./zm.^2) ...
	     +0.5*real(nz(m)*nz.*cmp1./(zm.*conj(zm))) ...
	     +0.5*kappa(m)*real(nz(m)^2*(conj(nz)-nz.*cmp1)./zm);
    K22(:,m)=0.25*real(nz(m)^2*(conj(nz)-nz.*cmp1)./zm);
  
  end
% *** correct diagonal terms ***
  K11(1:N+1:end)=0.5*kappa;
  K12(1:N+1:end)=0.25;
  K21(1:N+1:end)=0.25*kappa.^2;
  K22(1:N+1:end)=0.5*kappa;
%
  W=awzp(:,ones(1,N)).';
  MK=[K11.*W, K12.*W; K21.*W, K22.*W]; % assemble the matrix blocks
  MK=2/pi*MK;
  
  function [z,zp,nz,wzp,kappa,awzp,zinter,np,s]=zinit(theta,sinter, ...
						      sinterdiff,T,W,npan)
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
  zinter=zfunc(sinter,theta);
% *** some extra presicion gained from symmetry ***
  z(np/2+1:np)=conj(flipud(z(1:np/2)));
  zp(np/2+1:np)=-conj(flipud(zp(1:np/2)));
  zpp(np/2+1:np)=conj(flipud(zpp(1:np/2)));
  itmp=round(npan/2+1);
  zinter(itmp:npan+1)=conj(flipud(zinter(1:npan-itmp+2)));
% *************************************************
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
  awzp=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;

  function [z,nz,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref)
  denom=2^(nsub-level)*npan0*2^iref;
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
  awzp=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;
  
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));

  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
  
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));  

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
  
  function [wcmpC,wcmpH,wcmpS]=wCHSinit(a,b,ztg,zsc,wzp,io)
% *** ztgtr is target vector in transformed plane ***
  Ng=length(zsc);
  cc=(b-a)/2;
  ztgtr=(ztg-(b+a)/2)/cc;
  zsctr=(zsc-(b+a)/2)/cc;
  A=ones(Ng);
  for k=2:Ng
    A(:,k)=zsctr.*A(:,k-1);
  end
  p=zeros(Ng,1);
  r=zeros(Ng,1);
  s=zeros(Ng,1);
  c1=(1-(-1).^(1:Ng))./(1:Ng);
  c2=-(1/(1-ztgtr)+(-1).^(0:Ng-1)/(1+ztgtr));
  c3=-0.5*(1/(1-ztgtr)^2+(-1).^(1:Ng)/(1+ztgtr)^2);
  upp=log(1-ztgtr);
  loo=log(-1-ztgtr);
  if io==1 % point is outside
    if imag(ztgtr)>0 && abs(real(ztgtr))<1
      loo=loo+2i*pi;
    end
  else     % point is inside
    if imag(ztgtr)<0 && abs(real(ztgtr))<1
      loo=loo-2i*pi;    
    end
  end
  p(1)=upp-loo;
  r(1)=c2(1);
  s(1)=c3(1);
  for k=1:Ng-1
    p(k+1)=ztgtr*p(k)+c1(k);
    r(k+1)=k*p(k)+c2(k+1);  
    s(k+1)=0.5*k*r(k)+c3(k+1);
  end
  wcmpC=A.'\p/1i-wzp./(zsc-ztg)/1i;
  wcmpH=A.'\r/1i/cc-wzp./(zsc-ztg).^2/1i;
  wcmpS=A.'\s/1i/cc.^2-wzp./(zsc-ztg).^3/1i;
  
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

  function [f,fx,fy]=testfun(x,y,ifun)
% *** case 1 ***
  if ifun==1
    f=x.^2+y.^2+exp(x).*cos(y);
    fx=2*x+exp(x).*cos(y);
    fy=2*y-exp(x).*sin(y);
  elseif ifun==2
% *** case 2: the fundamental solution of the biharmonic equation in 2D ***
    x0=-1.0;
    y0=0;
    r2=(x-x0).^2+(y-y0).^2;
    f=r2.*log(r2);
    fx=2*(x-x0).*(log(r2)+1);
    fy=2*(y-y0).*(log(r2)+1);
  end
