  function testeq29
% test whether equation (27) in Jiang's 2013 JCP paper is correct
% for the modified biharmonic case. 
  close all
  format short E
  format compact

  lambda=2.0e0;    % parameter in the modified biharmonic equation
  theta=pi/2;  % corner opening angle
  npan0=30;
  iref=40;          % Coarse mesh refinement towards corner vertex

% **************************************************

  T=Tinit16;
  W=Winit16;

% *** Panels, points, and weights ***
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  [z,zp,nz,wzp,kappa,awzp,zinter,np,s]=zinit(theta,sinter,sinterdiff,T,W,npan);
  
  
  rho1=ones(np,1);
  rho2=2*kappa;
  n=20;
  u=zeros(n,1);
  zt=rand(n,1)+1i*rand(n,1);
  iout=Ineval(zt,theta,n);
  for k=1:n,
     
  [u(k),~]=regueval(lambda,zt(k),z,nz,awzp,rho1,rho2);
 
  end
  [1-iout, u]
  return
%
%
%
function iout=Ineval(zg,theta,np)
  iout=zeros(np,1);            % point assumed to be inside
  thetag=abs(angle(zg));
  iout(thetag>theta/2)=1;     % point is outside
  sg=0.5+thetag/theta;
  iout(abs(zg)>sin(pi*sg))=1; % point is outside
  function [u,uz]=regueval(lambda,zt,z,nz,awzp,rho1,rho2)
  [K1,K2,K1z,K2z]=repkernels(zt,z,nz,lambda);
  u=awzp'*(rho1.*K1+rho2.*K2);
  u=u*2/pi;

  uz=awzp'*(rho1.*K1z+rho2.*K2z);
  uz=uz*2/pi;


%
%
  function [K1,K2,K1z,K2z]=repkernels(ztarg,zs,nz,lambda)
% kernels for the representation of the solution and its derivatives
  zm = ztarg-zs;
  r1=abs(zm);
  r2=r1.*r1;
  r4=r2.*r2;

  rnu=real(nz.*conj(zm));
  rnu2=rnu.*rnu;
  rnu3=rnu.*rnu2;

  z=lambda*r1;
  z2=z.^2;
  z4=z2.*z2;
  
  [c0,c1,c2,c3,c4,c5]=cjseval(z);
  
  K1=-rnu./r2.*c1+rnu3./r4.*(c2-1+z2/8);
  K1=K1+rnu./r2/2;
  
  K2=(-0.5+rnu2./r2).*(c0-0.5);

  K1z = (-nz.*c1+3*nz.*rnu2./r2.*(c2-1+z2/8) + zm.*rnu./r2.*(c3-z2/8) ...
	 -zm.*rnu3./r4.*(c4-4+z2/4-z4/48))./r2;    
  K2z = (2*rnu.*nz.*(c0-0.5) + 0.5*zm.*c5 -zm.*rnu2./r2.*(c2-1+z2/8))./r2;
%
%
%
  function [c0,c1,c2,c3,c4,c5] = cjseval(z)
  dlim=0.4;
  k0=besselk(0,z);
  k1=besselk(1,z);

  z2=z.^2;
  z4=z2.*z2;
  
  zk1=z.*k1;
  z2k0=z2.*k0;
    
  c0=k0+2./z.*k1-2./z2;
  c1=3*c0+zk1+1/2;
  c2=4*c0+zk1;
  c3=12*c0+5*zk1+z2k0+1;
  c4=24*c0+8*zk1+z2k0;
  c5=2*c0+zk1;

  c0=c0+1/2;
  c2=c2+1-z2/8;
  c3=c3+z2/8;
  c4=c4+4-z2/4+z4/48;
  
  ind = intersect(find(z<dlim),find(z~=0)); % use asymptotic expansion for small z
  if ~isempty(ind)
    gamma=0.57721566490153286061;
    lnz=log(2./z(ind))-gamma;
    z2=z(ind).^2;
    z4=z2.^2;
    z6=z2.*z4;
    z8=z2.*z6;
    z10=z2.*z8;
    z12=z2.*z10;
    z14=z2.*z12;
    
    c0(ind) = z2/8.*((lnz+3/4)+(lnz+17/12).*z2/12+(lnz+43/24).*z4/384 ...
	          +(lnz+247/120).*z6/23040+(lnz+34/15).*z8/2211840 ...
              +(lnz+256/105).*z10/309657600 ...
              +(lnz+1447/560).*z12/59454259200 ...
	          +(lnz+13663/5040).*z14/14982473318400);
    c1(ind) = -z2/8.*((lnz-1/4)+(lnz+13/12).*z2/4 ...
              +(5*lnz+191/24).*z4/384+(7*lnz+1609/120).*z6/23040 ...
              +(lnz+97/45).*z8/245760 ...
              +(11*lnz+2711/105).*z10/309657600 ...
              +(13*lnz+18251/560).*z12/594542549200 ...
              +(lnz+13327/5040).*z14/998831554560);
    c2(ind) = -z4/48.*((lnz+11/12)+(lnz+37/24).*z2/16+(lnz+227/120).*z4/640 ...
              +(lnz+257/120).*z6/46080+(lnz+491/210).*z8/5160960 ...
              +(lnz+4201/1680).*z10/825753600 ...
	          +(lnz+13303/5040).*z12/178362777600 ...
	          +(lnz+2783/1008).*z14/49941577728000);
    c3(ind) = z4/16.*((lnz+7/12)+(5*lnz+161/24).*z2/48 ...
              +(7*lnz+1469/120).*z4/1920+(lnz+731/360).*z6/15360 ...
              +(11*lnz+5191/210).*z8/15482880 ...
              +(13*lnz+52933/1680).*z10/2477260800 ...
              +(lnz+12967/5040).*z12/35672555520 ...
	          +(17*lnz+46303/1008).*z14/149824733184000);
    c4(ind) = z6/384.*((lnz+25/24)+(lnz+197/120).*z2/20+(lnz+79/40).*z4/960 ...
              +(lnz+1859/840).*z6/80640+(lnz+4033/1680).*z8/10321920 ...
	          +(lnz+12883/5040).*z10/1857945600 ...
	          +(lnz+2711/1008).*z12/445906944000 ...
	          +(lnz+31117/11088).*z14/137339338752000);
    c5(ind) = -z2/4.*((lnz+1/4)+1/6*(lnz+7/6).*z2+1/128*(lnz+13/8).*z4 ...
              +(lnz+29/15).*z6/5760+(lnz+13/6).*z8/442368 ...
              +(lnz+989/420).*z10/51609600 ...
              +(lnz+3*67/80).*z12/8493465600 ...
              +(lnz+3337/1260).*z14/1872809164800);
  end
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
  nz(np/2+1:np)=conj(flipud(nz(1:np/2)));  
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
%
%
%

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

 