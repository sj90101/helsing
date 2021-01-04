  function figure1
% **************************************************
% *** taking out smooth blocks from Rcomp          *
% *** stable recursions in both directions         *
% *** Dirichlet problem of the biharmonic          * 
% *** equation on a curve with corners             *
% *** refined coarse mesh and field evaluation     *
% *** Last changed 2017-09-02 by Shidong Jiang     *
%
%     
% change 16 to arbitrary Ng
% 
% used only closeeval to see whether it's better than
% integration by parts in regular16c.m
%
% observation: closeeval seems to be better than
%              integration by parts for gradient
%              evaluation.
% **************************************************
  close all
  format longE
  format compact
% *** Comments on the parameters ************************************
%
% asymp: set asymp=1 if asymptotics is of prime concern
%        set asymp=0 if field evaluation is of prime concern
%
% iref:  Coarse mesh refinement towards corner vertex. Recommended
%        value is iref=0. A larger iref, in combination with dlim1=1,
%        could lead to speedups in the post-processor.
%
% *** User specified quantities *************************************
  theta=1.0*pi/2;  % corner opening angle
  t=theta*2/pi;    % tested case: t \in [0.4,1.7]
  nsub=100         % number of subdivisions
  asymp=0;         % see explanation above
  iref=0;          % Coarse mesh refinement towards corner vertex
  dlim1=1.5;       % closeness parameter for 16-point quadrature
  ngr=300;         % field evaluation at ngr^2 points
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain
% ****************************************************************
  T=Tinit16;
  W=Winit16;

% *** Panels, points, and weights ***
  npan0=10;
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  npan
  [z,~,nz,wzp,kappa,awzp,zinter,nzinter,np,~]=zinit(theta,sinter,sinterdiff,T,W,npan);
  
  figure
  hold on
  plot([zinter(1); z(1:32); zinter(3)],'r','LineWidth',2)
  plot([zinter(npan-1); z(np-31:np); zinter(end)],'r','LineWidth',2)
  plot([zinter(3); z(33:np-32); zinter(npan-1)],'b','LineWidth',2)
  zt=zinter(2)+zinter(npan);
  zt=zt/2;
  x=real(zt);
  y=imag(zt);
  text(x,y,'$\Gamma^\star$','Interpreter','LaTeX','FontSize',22,'Color','r')
  %title('Coarse Mesh')
  h=0.02;
  for i=1:length(zinter)
      plot([zinter(i)-h*nzinter(i) zinter(i)+h*nzinter(i)],'k','LineWidth',2)
  end
  axis equal
  axis off
  axis tight
  set(gca(), 'LooseInset', get(gca(), 'TightInset'));
 % printpdf(gcf,'fig1a.pdf')
  print('fig1a.eps','-depsc')

  iref=3;
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  npan
  [z,~,nz,wzp,kappa,awzp,zinter,nzinter,np,~]=zinit(theta,sinter,sinterdiff,T,W,npan);
  
  figure
  plot(z,'b','LineWidth',2)
  hold on
  
  for i=1:length(zinter)
      plot([zinter(i)-h*nzinter(i) zinter(i)+h*nzinter(i)],'k','LineWidth',2)
  end
  axis equal
  axis off
  axis tight
  %title('Fine Mesh')
  set(gca(), 'LooseInset', get(gca(), 'TightInset'));
  %printpdf(gcf,'fig1b.pdf')
  print('fig1b.eps','-depsc')
  
  function printpdf(h,outfilename)

    set(h, 'PaperUnits','centimeters');
    set(h, 'Units','centimeters');
    pos=get(h,'Position');
    set(h, 'PaperSize', [pos(3) pos(4)]);
    set(h, 'PaperPositionMode', 'manual');
    set(h, 'PaperPosition',[0 0 pos(3) pos(4)]);
    print('-dpdf',outfilename);
  return
  
  function [z,zp,nz,wzp,kappa,awzp,zinter,nzinter,np,s]=zinit(theta,sinter, ...
						      sinterdiff,T,W,npan)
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
  z=zfunc(s,theta) ;
  zp=zpfunc(s,theta);
  zpp=zppfunc(s,theta);
  zinter=zfunc(sinter,theta);
  zpinter=zpfunc(sinter,theta);
  
% *** some extra presicion gained from symmetry ***
  z(np/2+1:np)=conj(flipud(z(1:np/2)));
  zp(np/2+1:np)=-conj(flipud(zp(1:np/2)));
  zpp(np/2+1:np)=conj(flipud(zpp(1:np/2)));
  itmp=round(npan/2+1);
  zinter(itmp:npan+1)=conj(flipud(zinter(1:npan-itmp+2)));
  zpinter(itmp:npan+1)=conj(flipud(zpinter(1:npan-itmp+2)));
% *************************************************
  nz=-1i*zp./abs(zp);
  nzinter=-1i*zpinter./abs(zpinter);
  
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
 
  function [z,nz,wzp,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref)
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
  wzp=w.*zp;
  awzp=w.*abs(zp);
  kappa = imag(zpp./zp)./abs(zp);
 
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