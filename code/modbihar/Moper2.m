  function Moper2
% *** near-Cauchy-singular and near hypersingular field evaluations ***  
  format long
  format compact
  close all
  T=Tinit16;
  W=Winit16;
% *** User specified quantities ***
  icase=1             % near-Cauchy-singular
  icase=2             % near-hypersingular
  dlim1=1            % closeness parameter for 16-point quadrature
  npan=24
  ngr=200; 
  ngrtot=ngr^2;       % number of gridpoints
  xylim=[-0.61 0.61 -0.50 0.60];
% *********************************
%
  xg=linspace(xylim(1),xylim(2),ngr);
  yg=linspace(xylim(3),xylim(4),ngr);
  zg=zeros(ngrtot,1);
  for k=1:ngr
    zg((k-1)*ngr+(1:ngr))=xg(k)+1i*yg;
  end
  iout=Ineval(zg,ngrtot);  
%
  sinter=pi*linspace(-1,1,npan+1)';
  sinterdiff=2*pi*ones(npan,1)/npan;
  [z,~,~,~,wzp,awzp,zinter]=zinit(sinter,sinterdiff,T,W,npan,16);
%
  rho=z.^2+0.1./z;      % density corresponding to known solution
  if icase==1
    uref=real(-0.2*pi*iout./zg+2*pi*(1-iout).*zg.^2); % known solution
  elseif icase==2
    uref=real(0.2*pi*iout./zg.^2+4*pi*(1-iout).*zg); % known solution    
  end
%
  u=fieldcomp(rho,z,wzp,awzp,zinter,zg,dlim1,ngrtot,iout,npan,icase);
  fieldplot(u,xg,yg,xylim,ngr)    
  errplot(u,uref,xg,yg,xylim,ngr)

  function a1=fieldcomp(rho,z,wzp,awzp,zinter,zg,dlim1,ngrtot,iout,npan,icase)
% *** Initial screening ***
  disp('Screening starts')
  mylist=zeros(ngrtot,1); 
% *** 1 => regular evaluation outside
% *** 2 => regular evaluation inside
% *** 3 => some special close evaluation outside
% *** 4 => some special close evaluation inside
  panlen=zeros(npan,1);
  for k=1:npan
    panlen(k)=sum(awzp((k-1)*16+1:k*16));
  end
  for k=1:ngrtot
    if iout(k)
      mylist(k)=1;              % point is outside
    else
      mylist(k)=2;              % point is inside
    end
    for kk=1:npan
      myind=(kk-1)*16+1:kk*16;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim1 
	mylist(k)=mylist(k)+2;  % special evaluation needed
	break
      end
    end
  end
  mylist1=find(mylist==1)';
  mylist2=find(mylist==2)';
  mylist3=find(mylist==3)';
  mylist4=find(mylist==4)';
  evalpoints=length(mylist1)+length(mylist2)+length(mylist3)+length(mylist4);
  disp(['Number of evaluation points = ',num2str(evalpoints)])
  a1=zeros(ngrtot,1);
%
  disp('List1 starts')
  for k=mylist1
    a1(k)=regueval(z,zg(k),wzp,rho,icase);
  end
  disp('List2 starts')
  for k=mylist2
    a1(k)=regueval(z,zg(k),wzp,rho,icase);
  end
  disp('List3 starts')    
  for k=mylist3
    a1(k)=speceval(z,zinter,zg(k),wzp,rho,dlim1,panlen,npan,1,icase);
  end
  disp('List4 starts')    
  for k=mylist4
    a1(k)=speceval(z,zinter,zg(k),wzp,rho,dlim1,panlen,npan,0,icase);
  end

  function a1=regueval(z,zg,wzp,rho,icase)
  a1=real(rho.'*Ktarg(zg,z,wzp,icase));

  function a1=speceval(z,zinter,zg,wzp,rho,dlim1,panlen,npan,io,icase)
  a1=0;
  for k=1:npan
    myind=(k-1)*16+(1:16);
    zsc=z(myind);
    wzpsc=wzp(myind);
    rhosc=rho(myind);
    d=min(abs(zsc-zg))/panlen(k);
    if d>dlim1
      a1=a1+real(rhosc.'*Ktarg(zg,zsc,wzpsc,icase));
    else
      a=zinter(k);
      b=zinter(k+1);
      [CauC,HypC]=wCHinit(a,b,zg,zsc,wzpsc,io);
      a1=a1+real(rhosc.'*KtargClose(CauC,HypC,zg,zsc,wzpsc,icase));
    end
  end

  function u=Ktarg(ztarg,z,wzp,icase)
  if icase==1
    u=wzp/1i./(z-ztarg);
  elseif icase==2
    u=wzp/1i./(z-ztarg).^2;
  end
  
  function u=KtargClose(CauC,HypC,ztarg,z,wzp,icase)
  if icase==1
    u=wzp/1i./(z-ztarg);
    u=u+CauC;
  elseif icase==2
    u=wzp/1i./(z-ztarg).^2;
    u=u+HypC;
  end
    
  function iout=Ineval(zg,np)
  iout=zeros(np,1);                      % point assumed to be inside
  myang=angle(zg);
  iout(abs(zg)>abs(zfunc(myang)))=1;      % point is outside
  
  function errplot(u,uref,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=abs(uref((k-1)*ngr+(1:ngr))-u((k-1)*ngr+(1:ngr)));
  end
  F1=log10(F1);
  maxa_err=max(max(F1));
  disp(['max field error = ',num2str(max(max(F1)))])
  figure(2)
  imagesc(xg,yg,F1,[log10(eps) maxa_err]);      
  colormap(flipud(pink(256)))
  axis xy
  colorbar
  title('${\rm Log}_{10}$ of estimated field error','Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  
  function fieldplot(a1,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=a1((k-1)*ngr+(1:ngr));
  end
  figure(1)
  imagesc(xg,yg,F1);      
  colormap(jet)
  axis xy
  colorbar
  hold on
  title('Field evaluation','Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  drawnow

  function [z,zp,zpp,nz,wzp,awzp,zinter,np]=zinit(sinter,sinterdiff, ...
						  T,W,npan,Ng)
% *** discretization points and weights ***  
  np=Ng*npan
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*Ng+(1:Ng);
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  z=zfunc(s) ;
  zinter=zfunc(sinter');
  zp=zpfunc(s);
  zpp=zppfunc(s);
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
  awzp=abs(w.*zp);
%  arclength=ones(1,np)*awzp
%  area=0.5*imag(conj(z).'*wzp)
  
  function zout=zfunc(s)
  a=20/81;
  ns=5;
  R=9/20;
  zout=R*(1+a*sin(ns*s)).*exp(1i*s);

  function zpout=zpfunc(s)
  a=20/81;
  ns=5;
  R=9/20;
  zpout=R*(1i+ns*a*cos(ns*s)+1i*a*sin(ns*s)).*exp(1i*s);   
   
  function zppout=zppfunc(s)   
  a=20/81;
  ns=5;
  R=9/20;
  zppout=-R*(1+(ns*ns+1)*a*sin(ns*s)-2i*a*ns*cos(ns*s)).*exp(1i*s);   
  
  function [wcmpC,wcmpH]=wCHinit(a,b,ztg,zsc,wzp,io)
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
  c=(1-(-1).^(1:Ng))./(1:Ng);
  d=-(1/(1-ztgtr)+(-1).^(0:Ng-1)/(1+ztgtr));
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
  r(1)=d(1);
  for k=1:Ng-1
    p(k+1)=ztgtr*p(k)+c(k);
    r(k+1)=k*p(k)+d(k+1);  
  end
  wcmpC=A.'\p/1i-wzp./(zsc-ztg)/1i;
  wcmpH=A.'\r/1i/cc-wzp./(zsc-ztg).^2/1i;
  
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
