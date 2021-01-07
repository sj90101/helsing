  function qpdemo3b
% **************************************************************
% *** Example of QP upsampling.                                *
% *** A variant of "scheme B", eqs. (48,49), of the paper:     *
% *** "Variants of an explicit kernel-split panel-based..."    *
% *** http://dx.doi.org/10.1007/s10444-014-9383-y              *
% ***                                                          *
% *** In the original variant, "grid 1" and "grid 2" use       *
% *** different quadrature order and the number of panels is   *
% *** the same. In the present variant, the quadrature order   *
% *** is the same but the number of panels differ.             *
% ***                                                          *
% *** QP upsampling is used for the linear system (48)         *
% *** P upsampling is used for near-field plots (49)           *
% ***                                                          *
% *** Note that only the block-tridiagonal part of the matrix  *
% *** MAT2 is used => speedups are possible                    *  
% **************************************************************
  close all
  format compact
%
% *** user specified quantities ****************************
  itmax=100         % maximum number of GMRES iterations   *
  [qsc,rsc,tsc]=sourceinit;     % data from Ref.~[6]       *
  usource = rsc.*exp(1i*tsc);   % source points            *
  omega=280         % wave number                          *
  dlim1=1.1;        % closeness parameter grid 1           *
  dlim2=0.3;        % closeness parameter grid 2           *
  Ngrid=200;        % field evaluation at Ngrid^2 points   *
  npan1=240         % number of panels on grid 1           *
% **********************************************************
  T16=Tinit16;
  W16=Winit16;
  P=Pinit(T16);
  
  [P,PW]=IPinit(T,W);
  
  Q=Qinit(T16);
  npan2=2*npan1;
%
% *** system matrices on grid 1 & 2 ***
  disp('grid 1 begins')
  [MAT1,z1,~,wzp1,zinter1,np1]=Matgen(T16,W16,omega,npan1);
  disp('grid 2 begins')
  [MAT2,z2,nz2,wzp2,zinter2,np2]=Matgen(T16,W16,omega,npan2);
%
% *** QP upsampling for linear system ***
% *** Note: only block-tridiagonal part of MAT2 ever used ***
  disp('QP upsampling begins')
  for k=1:npan1
    myind1a=(k-1)*16+(1:16);
    myind2a=(k-1)*32+(1:32);
    for kk=-1:1
      kkk=mod(k+kk-1,npan1)+1;
      myind1b=(kkk-1)*16+(1:16);
      myind2b=(kkk-1)*32+(1:32);
%  *** QP upsampling is here. Could be commented out. ***
      %MAT1(myind1a,myind1b)=Q*MAT2(myind2a,myind2b)*P;
      MAT1(myind1a,myind1b)=PW*MAT2(myind2a,myind2b)*P;
     
    end
  end
%
% *** Solving main linear system on grid 1 ***
  disp('Solving main linear system begins')
  rhs=rhsinit(usource,qsc,omega,z1);
  [rho1,it]=myGMRES(MAT1,rhs,np1,itmax,eps);
  disp(['GMRES_iter=',num2str(it)])
%
% *** Post processing ***
  disp('Post processing begins')
  [xg,yg,zg,Ngridtot]=fieldtarginit(Ngrid);
  uref=urefinit(usource,qsc,zg,omega);
  [erru,urefmax]=fieldcomp(rho1,P,uref,z1,wzp1,zinter2,z2,wzp2,nz2,zg, ...
			   omega,dlim1,dlim2,Ngridtot,npan1,npan2,np1);
  fieldplot(uref,urefmax,z1,usource,xg,yg,Ngrid)
  errplot(erru,usource,xg,yg,Ngrid)  
% *** Main program ends ***
  
  function [MAT,z,nz,wzp,zinter,np]=Matgen(T,W,omega,npan)
  sint=pi*linspace(-1,1,npan+1)';
  sintdiff=pi*2*ones(npan,1)/npan;
  [z,zp,zpp,nz,wzp,awzp,w,zinter,np]=zinit(sint,sintdiff,T,W,npan);
  LogC=LogCinit(sintdiff,T,W,npan,np,1);
  K=Koperinit(LogC,z,zp,zpp,wzp,w,omega,np);
  S=Soperinit(LogC,z,zp,awzp,sintdiff,omega,np,16);
  MAT=K-0.5i*omega*S;

  function rhs=rhsinit(usource,qsc,omega,z1)
  g=0;
  for k=1:5
    g=g+qsc(k)*besselh(0,omega*abs(usource(k)-z1));     
  end
  rhs=2*g;
  
  function [erru,urefmax]=fieldcomp(rho1,P,uref,z1,wzp1,zinter2,z2, ...
		wzp2,nz2,zg,omega,dlim1,dlim2,Ngridtot,npan1,npan2,np1)
% *** Initial screening ***
  disp('Screening')
  mylist=zeros(Ngridtot,1); 
% *** 1 => regular evaluation on coarse grid
% *** 2 => some special close evaluation on coarse grid
  panlen1=zeros(npan1,1);
  for k=1:npan1
    panlen1(k)=sum(abs(wzp1((k-1)*16+1:k*16)));
  end
  panlen2=zeros(npan2,1);
  for k=1:npan2
    panlen2(k)=sum(abs(wzp2((k-1)*16+1:k*16)));
  end
  for k=1:Ngridtot
    inout=Ineval(zg(k));
    if inout
      mylist(k)=1;
      for kk=1:npan1
	myind=(kk-1)*16+1:kk*16;
	d=min(abs(z1(myind)-zg(k)))/panlen1(kk);
	if d<dlim1 && mylist(k)<=2
	  mylist(k)=2;
	end
      end
    end
  end
  mylist1=find(mylist==1)';
  mylist2=find(mylist==2)';
  mylist12=[mylist1 mylist2];
  urefmax=max(abs(uref(mylist12)));
  length1=length(mylist1)
  length2=length(mylist2)
  disp(['evalpoints=',num2str(length1+length2)])
%
  disp('List1')
  for k=mylist1
    Unum=rho1.'*standard(zg(k),z1,wzp1,omega);
    erru(k)=abs(uref(k)-Unum)/urefmax;  
  end
%
  disp('List2')    
% *** P upsampling for near-field evaluation ***
  rho2=zeros(2*np1,1);
  for k=1:npan1
    rho2((k-1)*32+(1:32))=P*rho1((k-1)*16+(1:16));
  end
  for k=mylist2
    ztarg=zg(k);
    Unum=0;
    for kk=1:npan1
      myind=(kk-1)*16+1:kk*16;
      zsc=z1(myind);
      d=min(abs(zsc-ztarg))/panlen1(kk);
      if d>dlim1
	wzp=wzp1(myind);
	rho=rho1(myind);
        Unum=Unum+rho.'*standard(ztarg,zsc,wzp,omega);      
      else
	myindD=(kk-1)*32+1:kk*32;
	zscD=z2(myindD);
	d=min(abs(zscD-ztarg))/panlen1(kk);
	if d>dlim2
	  wzpD=wzp2(myindD);
	  rhoD=rho2(myindD);
	  Unum=Unum+rhoD.'*standard(ztarg,zscD,wzpD,omega);      	
	else
	  kka=2*kk-1;
	  myinda=(kka-1)*16+1:kka*16;
	  zsca=z2(myinda);
	  wzpa=wzp2(myinda);
	  rhoa=rho2(myinda);
	  nza=nz2(myinda);
	  da=min(abs(zsca-ztarg))/panlen2(kka);
	  if da>dlim1
            kern=standard(ztarg,zsca,wzpa,omega);
	  else
	    kern=special(nza,zinter2,kka,ztarg,zsca,wzpa,omega);
	  end
	  Unum=Unum+rhoa.'*kern;
%
	  kkb=2*kk;
	  myindb=(kkb-1)*16+1:kkb*16;
	  zscb=z2(myindb);
	  wzpb=wzp2(myindb);
	  rhob=rho2(myindb);
	  nzb=nz2(myindb);
	  db=min(abs(zscb-ztarg))/panlen2(kkb);
	  if db>dlim1
            kern=standard(ztarg,zscb,wzpb,omega);	  
	  else
	    kern=special(nzb,zinter2,kkb,ztarg,zscb,wzpb,omega);
	  end
	  Unum=Unum+rhob.'*kern;
	end
      end
    end
    erru(k)=abs(uref(k)-Unum)/urefmax;
  end

  function kern=standard(zt,z,wzp,omega)
  awzp=abs(wzp);
  kern=Ktarg(zt,z,wzp,omega)-0.5i*omega*Starg(zt,z,awzp,omega);

  function kern=special(nz,zinter,kk,ztarg,zsc,wzp,omega)
  a=zinter(kk);
  b=zinter(kk+1);
  zmid=b+a;
  zdif=b-a;     
  cc=zdif/2;
  ztgtr=(2*ztarg-zmid)/zdif;
  zsctr=(2*zsc-zmid)/zdif;
  awzp=abs(wzp);
  LogC=LGIcompRecFEX(ztgtr,zsctr,ztarg,zsc,nz,awzp,cc);	  
  CauC=M1IcompRecFEX(ztgtr,zsctr,wzp./(zsc-ztarg));
  kern=KtargClose(LogC,CauC,ztarg,zsc,wzp,omega) ...
	-0.5i*omega*StargClose(LogC,ztarg,zsc,awzp,omega);
  
  function uref=urefinit(usource,qsc,zg,omega)
  uref=0;
  for k=1:5
    uref=uref+qsc(k)*besselh(0,omega*abs(usource(k)-zg));
  end
  
  function [xg,yg,zg,Ngridtot]=fieldtarginit(Ngrid)
  Ngridtot=Ngrid*Ngrid;
  xg=linspace(-0.75,0.75,Ngrid);
  yg=linspace(-0.75,0.75,Ngrid);
  zg=zeros(Ngridtot,1);
  for k=1:Ngrid
    zg((k-1)*Ngrid+(1:Ngrid))=xg(k)+1i*yg;
  end
  
  function fieldplot(uref,urefmax,z1,usource,xg,yg,Ngrid)
  set(0,'DefaultAxesFontSize',12)
  a0=real(uref);
  F1=zeros(Ngrid);
  for k=1:Ngrid
    F1(1:Ngrid,k)=a0((k-1)*Ngrid+(1:Ngrid));  
  end
  figure(1)
  mymax=urefmax;
  imagesc(xg,yg,F1,[-mymax mymax]);      
  colormap(jet)
  axis xy
  colorbar
  hold on
  fill(real(z1),imag(z1),'w','EdgeColor','w')  
  plot(real(usource),imag(usource),'*','Color',[0 0.5 0])  
  title('Real\{{\itu}({\itr})\} at {\itk}=280')
  xlabel('{\itx}')
  ylabel('{\ity}')
  axis([-0.75 0.75 -0.75 0.75])
  axis square
  drawnow
  
  function errplot(erru,usource,xg,yg,Ngrid)
  erru(erru<eps)=eps;
  F1=zeros(Ngrid);
  for k=1:Ngrid
    F1(1:Ngrid,k)=log10(erru((k-1)*Ngrid+(1:Ngrid)));
  end
  figure(2)
  imagesc(xg,yg,F1);      
  colormap(flipud(pink))
  axis xy
  colorbar
  title('Log_{10} of estimated error in {\itu}({\itr})')
  xlabel('{\itx}')
  ylabel('{\ity}')
  hold on
  plot(real(usource),imag(usource),'*','Color',[0 0.5 0])  
  axis([-0.75 0.75 -0.75 0.75])
  axis square
  drawnow    

  function [z,zp,zpp,nz,wzp,awzp,w,zinter,np]=zinit(sint,sintdiff,T,W,npan)
% *** discretization points and weights ***  
  Ng=length(T);
  np=Ng*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*Ng+1:k*Ng;
    sdif=sintdiff(k)/2;
    s(myind)=(sint(k)+sint(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  z=zfunc(s) ;
  zinter=zfunc(sint');
  zp=zpfunc(s);
  zpp=zppfunc(s);
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
  awzp=abs(wzp);
  
  function fout=Ineval(z)
  fout=1;
  myang=angle(z);
  if abs(z)<abs(zfunc(myang))
    fout=0;
  end
  
  function S=Soperinit(LogC,z,zp,awzp,sintdiff,omega,np,NG)
  evec=ones(1,np);
  S=besselh(0,omega*abs(z(:,evec)-z(:,evec).')).*awzp(:,evec)';
  myind=find(LogC);
  S(myind)=S(myind)+2i/pi*(real(S(myind)).*LogC(myind));
  tmp=1+2i/pi*(log(omega/2)-psi(1));
  for m=1:np
    dsd=sintdiff(fix((m-1)/NG)+1)/2;
    S(m,m)=(2i/pi*(LogC(m,m)+log(dsd*abs(zp(m))))+tmp)*awzp(m);
  end
  S=1i/2*S;
  
  function K=Koperinit(LogC,z,zp,zpp,wzp,w,omega,np)
  evec=ones(1,np);
  TMP=omega*abs(z(:,evec)-z(:,evec).');
  K=TMP.*besselh(1,TMP).*imag(wzp(:,evec).'./(z(:,evec)-z(:,evec).'));
  K(1:np+1:np^2)=1i/pi*imag(zpp./zp).*w;  
  myind=find(LogC);
  K(myind)=K(myind)+2i/pi*(real(K(myind)).*LogC(myind));
  K=1i/2*K;

  function u=Starg(ztarg,z,awzp,omega)
  u=1i/4*besselh(0,omega*abs(ztarg-z)).*awzp;
  
  function u=Ktarg(ztarg,z,wzp,omega)
  tmp=omega*abs(z-ztarg);
  u=1i/4*tmp.*besselh(1,tmp).*imag(wzp./(ztarg-z));

  function u=StargClose(LogC,ztarg,z,awzp,omega)
  u=besselh(0,omega*abs(ztarg-z)).*awzp;
  u=u+2i/pi*(real(u).*LogC);
  u=1i/4*u;
  
  function u=KtargClose(LogC,CauC,ztarg,z,wzp,omega)
  tmp=omega*abs(z-ztarg);
  u=tmp.*besselh(1,tmp).*imag(wzp./(ztarg-z));
  u=u+2i/pi*(real(u).*LogC+CauC);  
  u=1i/4*u;
  
  function [x,it]=myGMRES(A,b,n,m,tol)
% *** GMRES with low-threshold stagnation control ***
  V=zeros(n,m+1);
  H=zeros(m);
  cs=zeros(m,1);
  sn=zeros(m,1);
  bnrm2=norm(b);
  V(:,1)=b/bnrm2;
  s=bnrm2*eye(m+1,1);
  for it = 1:m                                  
    it1=it+1;                                   
    w=A*V(:,it);
    for k = 1:it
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
    [cs(it),sn(it)]=rotmatc(H(it,it),wnrm2);     
    H(it,it)= cs(it)*H(it,it)+sn(it)*wnrm2;
    s(it1) =-sn(it)*s(it);                      
    s(it)  = cs(it)*s(it);                         
    myerr=abs(s(it1))/bnrm2;
    if (myerr<=tol)||(it==m)                     
      disp(['predicted_residual=',num2str(myerr)])
      y=triu(H(1:it,1:it))\s(1:it);             
      x=fliplr(V(:,1:it))*flipud(y);
      disp(['true_residual=',num2str(norm(x+A*x-b)/bnrm2)])
      break
    end
  end

  function [c,s]=rotmatc(a,b)
  if  b==0
    c=1;
    s=0;
  else
    temp=b/a;
    c=abs(a)/sqrt(abs(a)^2+abs(b)^2);
    s=temp*c;
  end
  
  function zout=zfunc(p)
  a=20/81;
  ns=5;
  R=9/20;
  zout=R*(1+a*sin(ns*p)).*exp(1i*p);

  function zpout=zpfunc(p)
  a=20/81;
  ns=5;
  R=9/20;
  zpout=R*(1i+ns*a*cos(ns*p)+1i*a*sin(ns*p)).*exp(1i*p);   
   
  function zppout=zppfunc(p)   
  a=20/81;
  ns=5;
  R=9/20;
  zppout=-R*(1+(ns*ns+1)*a*sin(ns*p)-2i*a*ns*cos(ns*p)).*exp(1i*p);   
  
  function M1=LogCinit(pinterdiff,T,W,nseg,N,iper)
% *** Corrections to Logarithmic potential log(|tau-z|) ***   
% *** block-tri-diagonal output ***
% *** iper=0,1 (0 is open arc, 1 is closed contour) ***
  Ng=length(T);
  [TMP,~]=LGIcompRecR(0,1,T);
  TMP=TMP./W(:,ones(1,Ng)).';
  M1=zeros(N);
  if iper==1
    kstart=1;
    kend=nseg;  
  else
    kstart=2;
    kend=nseg-1;  
  end
% *** central blocks ***
  for k=1:nseg
    myind=(k-1)*Ng+1:k*Ng;
    DUM=-log(abs(T(:,ones(1,Ng))'-T(:,ones(1,Ng))));
    DUM(1:Ng+1:Ng^2)=0;
    M1(myind,myind)=DUM+TMP;
  end
% *** superdiagonal blocks (targets to the left) ***
  for k=kstart:nseg
    myinds=(k-1)*Ng+1:k*Ng;
    km1=mod(k-2,nseg)+1;
    mi=(km1-1)*Ng+1:km1*Ng;       
    alpha=pinterdiff(km1)/pinterdiff(k);          
    [TMP,accept]=LGIcompRecR(-1-alpha,alpha,T);
    na=length(accept);
    DUM=-log(abs(T(:,ones(1,na))'-alpha*T(accept,ones(1,Ng))+alpha+1));
    M1(mi(accept),myinds)=DUM+TMP(accept,:)./W(:,ones(1,na)).';
  end
% *** subdiagonal blocks (targets to the right) ***
  for k=1:kend
    myinds=(k-1)*Ng+1:k*Ng;
    kp1=mod(k,nseg)+1;
    mi=(kp1-1)*Ng+1:kp1*Ng;       
    alpha=pinterdiff(kp1)/pinterdiff(k);               
    [TMP,accept]=LGIcompRecR(1+alpha,alpha,T);
    na=length(accept);
    DUM=-log(abs(T(:,ones(1,na))'-alpha*T(accept,ones(1,Ng))-alpha-1));
    M1(mi(accept),myinds)=DUM+TMP(accept,:)./W(:,ones(1,na)).';
  end
  if iper==1
    M1=sparse(M1);
  end

  function M1IV=M1IcompRecFEX(ztgtr,zsctr,kern)
% *** ztgtr is target vector in transformed plane ***
  Ng=length(zsctr);
  A=ones(Ng);
  for k=2:Ng
    A(:,k)=A(:,k-1).*zsctr;
  end
  p=zeros(Ng,1);
  c=((1-(-1).^(1:Ng))./(1:Ng))';
  upp=log(1-ztgtr);
  loo=log(-1-ztgtr);
  if imag(ztgtr)>0 && abs(real(ztgtr))<1
    loo=loo+2i*pi;
  end
  p(1)=upp-loo;
  for k=2:Ng
    p(k)=ztgtr*p(k-1)+c(k-1);
  end
  M1IV=real((A.'\p-kern)/1i);

  function LGIV=LGIcompRecFEX(ztgtr,zsctr,ztg,zsc,nz,awzp,cc)
% *** absolute values, transformed ztarg and z ***
  Ng=length(zsctr);
  A=ones(Ng);
  for k=2:Ng
    A(:,k)=A(:,k-1).*zsctr;
  end
  p=zeros(Ng+1,1);
  q=zeros(Ng,1);
  c=((1-(-1).^(1:Ng))./(1:Ng))';
  upp=log(1-ztgtr);
  loo=log(-1-ztgtr);
  if imag(ztgtr)>0 && abs(real(ztgtr))<1
    loo=loo+2i*pi;
  elseif imag(ztgtr)>0 && real(ztgtr)>1    
    loo=loo+2i*pi;
    upp=upp+2i*pi;    
  end
  p(1)=upp-loo;
  p111=upp+loo;
  for k=2:Ng+1
    p(k)=ztgtr*p(k-1)+c(k-1);
  end
  q(1:2:Ng-1)=(p111-p(2:2:Ng))./(1:2:Ng-1)';
  q(2:2:Ng)=(p(1)-p(3:2:Ng+1))./(2:2:Ng)';
  LGIV=log(abs(cc))+imag(cc*conj(nz).*((A.')\q./awzp));
  LGIV=LGIV-log(abs(zsc-ztg));

  function [LGIV,accept]=LGIcompRecR(trans,mscale,T)
% *** T is target vector, sources on canonical interval ***
  Ng=length(T);
  if Ng==32
    tol=1.4;
  else
    tol=2;
  end
  LGIV=zeros(Ng);
  A=ones(Ng);
  for k=2:Ng
    A(:,k)=A(:,k-1).*T;
  end
  accept=1:Ng;
  T=trans+mscale*T;
  accept=accept(abs(T)<tol);
  p=zeros(Ng+1,1);
  q=zeros(Ng,1);
  c=((1-(-1).^(1:Ng))./(1:Ng))';
  for j=1:Ng
    p(1)=log(abs((1-T(j))/(1+T(j))));
    p111=log(abs(1-T(j)^2));
    for k=2:Ng+1
      p(k)=T(j)*p(k-1)+c(k-1);
    end
    q(1:2:Ng-1)=(p111-p(2:2:Ng))./(1:2:Ng-1)';
    q(2:2:Ng)=(p(1)-p(3:2:Ng+1))./(2:2:Ng)';
    LGIV(j,:)=q.'/A;
  end
  
  function P=Pinit(T16)
  A=ones(16);
  AA=ones(32,16);
  T32=[T16-1;T16+1]/2;
  for k=2:16
    A(:,k)=A(:,k-1).*T16;
    AA(:,k)=AA(:,k-1).*T32;         
  end
  P=AA/A;
  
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
  %[~,~,U,~]=legeexps(16);
  IP=legepols(T2,15)*U;

  IPW=IP.*(W2*(1./W)');
  
  function Q=Qinit(T16)
  A=ones(16);
  for k=2:16
    A(:,k)=A(:,k-1).*T16;
  end
  T8a=2*T16(1: 8)+1;
  T8b=2*T16(9:16)-1;  
  AAa=ones(8,16);
  AAb=ones(8,16);
  for k=2:16
    AAa(:,k)=AAa(:,k-1).*T8a;
    AAb(:,k)=AAb(:,k-1).*T8b;  
  end
  Q=[AAa/A zeros(8,16);zeros(8,16) AAb/A];
  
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

  function [qsc,rsc,tsc]=sourceinit
% *** data from Hao, Barnett, Martinsson & Young (2014) ***
  qsc=[0.218959186328090360529;
       0.047044616214486127681;
       0.678864716868318951448;
       0.679296405836612215978;
       0.934692895940827606083];
  rsc=[0.138350207748985959411;
       0.151941637206795460147;
       0.183096534611236566592;
       0.103457211052746148039;
       0.105346163504452527970];
  tsc=[3.328204471973680078634;
       4.216955948956758071233;
       0.048369130493814034566;
       2.409071583365855584447;
       0.419982164675631708395];
