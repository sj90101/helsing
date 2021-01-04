  function testeq29a
% test whether equation (27) in Jiang's 2013 JCP paper is correct
% for the biharmonic case. 
  close all
  format short E
  format compact


  theta=1.0*pi/2;      % corner opening angle
  npan0=24;        % number of un-refined coarse panels
  nsub=120         % number of subdivisions
  asymp=0;         % see explanation above
  iref=0;          % Coarse mesh refinement towards corner vertex

  T=Tinit16;
  W=Winit16;

% *** Panels, points, and weights ***
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  [z,zp,nz,wzp,kappa,awzp,zinter,np,s]=zinit(theta,sinter,sinterdiff,T,W,npan);
  
  rho1=ones(np,1);
  rho2=2*kappa;
  n=10;
  u=zeros(n,1);
  uz=zeros(n,1);
  zt=(rand(n,1)+1i*rand(n,1))/2+0.5;
  iout=Ineval(zt,theta,n);
  
  z0=zfunc(0,theta);
  zp01=zpfunc([0;1],theta);
  nz01=-1i*zp01./abs(zp01);
  
  uref=zeros(n,1);
  uzref=zeros(n,1);
  
  for k=1:n,
     
  [u(k),uz(k)]=regueval(zt(k),z,nz,wzp,awzp,rho1,rho2);
  uref(k)=K3targ(z0-zt(k),nz01(2))-K3targ(z0-zt(k),nz01(1));
  uzref(k)=K3ztarg(z0-zt(k),nz01(2))-K3ztarg(z0-zt(k),nz01(1));  
  end
  [1-iout, abs(u-uref) abs(uz-uzref)]
  return
  
  
  function [u,uz]=regueval(zt,z,nz,wzp,awzp,rhox,rhoy)
  u=rhox.'*K1targ(z-zt,nz,wzp)+rhoy.'*K2targ(z-zt,nz,wzp);
  %u=(u+rhoy.'*awzp*0.25)/pi;
  u=u/pi;
  uz=(rhox.'*K1ztarg(z-zt,nz,wzp)+rhoy.'*K2ztarg(z-zt,nz,wzp))/pi;
%
%
  function K3=K3targ(zm,nz)
  rtau=imag(conj(nz).*zm);
  K3=rtau.*real(nz./zm)/2/pi;
%
  function K3z=K3ztarg(zm,nz)
  rtau=imag(conj(nz).*zm);
  K3z=(-1i*nz.*real(nz./zm)+rtau.*conj(nz./zm.^2))/2/pi;
  
  function K1=K1targ(zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=real(f1a.*wzp./zm.^2/1i);

  function K2=K2targ(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);    
  K2=f2.*real(wzp./zm/1i);
  K2=K2+abs(wzp)*0.25;
%   K2=K2-0.5*(log(abs(zm))+1).*abs(wzp);
%   K2=K2/2;
  
  function K1z=K1ztarg(zm,nz,wzp)
  f1=0.5*real(conj(nz).*zm).*nz;
  K1z=conj(2*f1.*wzp./zm.^3/1i+0.5*wzp./zm.^2/1i) ...
      -0.5*nz.*real(nz.*wzp./zm.^2/1i);
  K1z=K1z-0.5*conj(wzp./zm.^2/1i);
  
  function K2z=K2ztarg(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2z=conj(f2.*wzp./zm.^2/1i)+0.5*nz.*real(wzp./zm/1i);
  
 
  function iout=Ineval(zg,theta,np)
  iout=zeros(np,1);            % point assumed to be inside
  thetag=abs(angle(zg));
  iout(thetag>theta/2)=1;     % point is outside
  sg=0.5+thetag/theta;
  iout(abs(zg)>sin(pi*sg))=1; % point is outside
  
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
  kappa = imag(zpp./zp)./abs(zp);
  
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

