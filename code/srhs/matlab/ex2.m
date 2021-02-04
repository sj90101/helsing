  function ex2
% ************************************************
% * The one-corner geometry 
% *
% * RCIP with singular or nearly singular rhs
% *
% * the exterior Dirichlet Helmholtz problem
% *
% * based on demo11e.m and simple14.m
% *
% * last modified on 01-26-2021
% *
% ************************************************

  close all
  format long
  format compact
  set(0,'DefaultAxesFontSize',12)
% *** User specified quantities **********************
  theta=pi/2;  % corner opening angle
  nsubup=150;          % number of levels in recursion  
  zsource=1e-10;
  %zsource=0;
  omega=10;         % wave number                          
  npan=56;          % number of panels on coarse mesh 
  
%  dlim=1.6;         % closeness parameter   for case (a) 
  dlim=2.0;         % closeness parameter   for case (b)               
  %Ng=300;           % field evaluation at Ng^2 points      
  Ng=200;           % field evaluation at Ng^2 points      
% ****************************************************
  T16=Tinit16;
  W16=Winit16;
  
  t1=cputime;
%
% *** Pbc and PWbc prolongation matrices ***
  [IP,IPW]=IPinit(T16,W16);
  Pbc  =blkdiag(IP ,IP );
  PWbc =blkdiag(IPW,IPW);
  PbcL =blkdiag(eye(16),Pbc ,eye(16));
  starS=17:48;
  starL=17:80;
  circL=[1:16 81:96];
%
% *** Initializers and an estimate of nsubup ***
  R0=initializeR(theta,omega,Pbc,PWbc,T16,W16,starS,starL,circL);
  Rf0=initializeRf(R0,theta,omega,PWbc,T16,W16,starS,starL,circL);
  sidiloc=[1;0.5;0.5;0.5;0.5;1];
  LogCloc=LogCinit(sidiloc,T16,W16,6,96,0);
%
% *** Panels, discretization points, and weights ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan;
  [z,zp,zpp,nz,w,wzp,awzp,zinter,np]=zinit(theta,sinter,sinterdiff,T16,W16,npan);
  Ngtot=Ng*Ng;
  xg=linspace(-0.1,1.1,Ng);
  yg=linspace(-0.53,0.53,Ng);
  zg=zeros(Ngtot,1);
  for k=1:Ng
    zg((k-1)*Ng+(1:Ng))=xg(k)+1i*yg;
  end
  
%
% *** The K_coa^\circ matrix is set up ***
  LogC=LogCinit(sinterdiff,T16,W16,npan,np,1);
  TMP=TMPinit(z,sinter,sinterdiff,T16,theta,npan,np);
  K=Koperinit(LogC,TMP,zp,zpp,wzp,w,omega,np);
  S=Soperinit(LogC,TMP,zp,awzp,sinterdiff,omega,np);
  Kcirc=K-0.5i*omega*S;
  clear LogC K S
  
  starind=[np-31:np 1:32];
  Kcirc(starind,starind)=zeros(64);
%
  fcoa=f(z,omega); % the singular right-hand side
  fcirccoa=fcoa;
  fcirccoa(starind)=0;
%
  nsub=[500 50:nsubup]; % reference solution taken at nsub=500
  
  nsub=112;
  
  nplot=length(nsub);
  myerrq=zeros(nplot,1);
  myerrqfin=zeros(nplot,1);
  R=speye(np);
  for ik=1:nplot
    [sinterfin,sinterfindiff,npanfin]=panelinit(nsub(ik),npan);
    [zfin,~,~,nzfin,~,wzpfin,~,zinterfin,npfin]=zinit(theta,sinterfin, ...
					    sinterfindiff,T16,W16,npanfin);
%
% *** Recursion for the R matrix ***
    [R(starind,starind),rf,Rstor,rfstor,Kstor,fibstor]=Rcomp(LogCloc,R0,Rf0, ...
			theta,omega,T16,W16,Pbc,PWbc,starS,starL,circL,nsub(ik),npan);
    
%
% *** Solving main linear system for vtilde ***
    rfstarcoa=rf;
    rhs=fcirccoa-Kcirc(:,starind)*rfstarcoa;
    [vtilde,it]=myGMRESR(Kcirc,R,rhs,np,100,eps);
    
    dt=cputime-t1;
    disp(['constrction and solve time = ', num2str(dt)])
    disp(['GMRES iter = ',num2str(it)])
%
    pts2=16*(2+nsub(ik));
% *** Reconstruction of vfin on Gamma^{\star} ***
    vt=vtilde(starind);
    vfinloc=zeros(2*pts2,1);
    for k=nsub(ik):-1:1
      Kcirc1=Kstor(:,:,k);
      MAT=eye(96)+Kcirc1;
      tmp=PbcL*vt;
      vt=tmp-Kcirc1*SchurBanaLs(MAT,Rstor(:,:,k),tmp,starL,circL);
      myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
      vfinloc(myindL)=vt(circL);
      vt=vt(starL);
    end
    vfinloc(pts2-31:pts2+32)=Rstor(:,:,1)*vt;
    vfin=[vfinloc(pts2+1:2*pts2);vtilde(33:np-32);vfinloc(1:pts2)];
%
% *** Reconstruction of gfin on Gamma^{\star} ***
    gt=zeros(64,1);   % smooth part
    gfinloc=zeros(2*pts2,1);
    for k=nsub(ik):-1:1
      Kcirc1=Kstor(:,:,k);
      MAT=eye(96)+Kcirc1;    
      rf=fibstor(:,k);
      rf(starL)=rfstor(:,k);
      tmp=PbcL*gt;
      gt=tmp-Kcirc1*(SchurBanaLs(MAT,Rstor(:,:,k),tmp,starL,circL) ...
		      +SchurBanaLsrf(MAT,Rstor(:,:,k),rf,starL,circL));
      myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
      gfinloc(myindL)=fibstor(circL,k)+gt(circL);
      gt=gt(starL);    
    end
    gfinloc(pts2-31:pts2+32)=rfstor(:,1)+Rstor(:,:,1)*gt;
    gfin=[gfinloc(pts2+1:2*pts2);zeros(np-64,1);gfinloc(1:pts2)];
%
% *** Post processing ***
    rhofin=vfin+gfin;
    rhohat=R*vtilde;
    rhohat(starind)=rhohat(starind)+rfstarcoa;
%
    q=rhohat.'*abs(wzp);
    qfin=rhofin.'*abs(wzpfin);
    if ik==1
      qref=q;
    else
      disp(['Number of distinct recursion steps = ',num2str(nsub(ik))])    
      qref
      q
      qfin
      myerrq(ik-1)=abs(qref-q)/abs(qref);
      myerrqfin(ik-1)=abs(qref-qfin)/abs(qref);
      alpha=1;
      myplot(myerrq,myerrqfin,nsub,ik,nsubup,alpha)
    end
  end
%
% *** Reference solution ***
  Uref=f(zg,omega)/2;
%
% *** Field evaluation ***
  fieldcomp(theta,omega,rhohat,z,nz,wzp,awzp,zinter,rhofin,zfin,nzfin, ...
	    wzpfin,zinterfin,xg,yg,zg,zsource,Uref,dlim,Ngtot,npanfin,npan,Ng)
  
  function fout=f(z,omega,zsource)
  % right hand side function
  if nargin<3
    zsource=1e-10; % case (b)
    %zsource=0; % case (a)
  end
  r=abs(zsource-z);
%  fout=2*besselh(0,omega*r); % case (a) monopole
  x=real(zsource-z);
%  y=imag(zsource-z);
  fout=besselh(1,omega*r).*x./r; % case (b) dipole
%  fout=besselh(1,omega*r).*y./r; % dipole
%  fout=besselh(2,omega*r).*(1-2*y.^2./r.^2); % quadruple
%  fout=besselh(2,omega*r).*x.*y./r.^2; % quadruple
  
  function fout=f0(z,omega,zsource)
% *** leading homogeneous behviour ***
  if nargin<3
    zsource=1e-10; % case (b)
%    zsource=0; % case (a)
  end
  r=abs(zsource-z);
%  fout=2*besselh(0,omega*r); % case (a) monopole
  x=real(zsource-z);
  fout=besselh(1,omega*r).*x./r; % case (b) dipole


  function fieldcomp(theta,omega,rhohatcoa,zcoa,nzcoa,wzpcoa,awzpcoa, ...
	zinter,rhofin,zfin,nzfin,wzpfin,zinterfin,xg,yg,zg,zsource, ...
	Uref,dlim,Ngtot,npanfin,npan,Ng)
  disp('Screening starts')
% *** 0 => no evaluation
% *** 1 => regular evaluation on coarse grid
% *** 2 => some close evaluation on coarse grid
% *** 3 => some close evaluation on fine grid
  t1=cputime;
  cornpan=[1 npan];
  panlen=zeros(npan,1);
  for k=1:npan
    panlen(k)=sum(awzpcoa((k-1)*16+1:k*16));
  end
  inout=Ineval(zg,theta,Ngtot);
  mylist=inout;
  for k=1:Ngtot
    if inout(k)
      for kk=1:npan
	myind=(kk-1)*16+1:kk*16;
	d=min(abs(zcoa(myind)-zg(k)))/panlen(kk);
	if d<dlim && mylist(k)<=2
	  mylist(k)=2;
	  if isempty(find(kk==cornpan,1))==0
	    mylist(k)=3;
	  end
	end
      end
    end
  end
  mylist1=find(mylist==1)';
  mylist2=find(mylist==2)';
  mylist3=find(mylist==3)';
  evalpoints=length(mylist1)+length(mylist2)+length(mylist3);
  disp(['Number of evaluation points = ',num2str(evalpoints)])
  a1=eps*ones(Ngtot,1);
%
  disp('List1 starts')
  disp(['Number of points in list 1 = ', num2str(length(mylist1))])
  for k=mylist1
    tmp=omega*abs(zcoa-zg(k));
    Unum=rhohatcoa.'*(Ktarg(tmp,zg(k),zcoa,wzpcoa) ...
		     -0.5i*omega*Starg(tmp,awzpcoa));
    a1(k)=abs(Uref(k)-Unum);  
  end
				%
  max(a1(mylist1))
  disp('List2 starts')  
  disp(['Number of points in list 2 = ', num2str(length(mylist2))])
  for k=mylist2
    Unum=0;
    for kk=1:npan
      myind=(kk-1)*16+1:kk*16;
      zsc=zcoa(myind);
      wzp=wzpcoa(myind);
      awzp=abs(wzp);
      rhohat=rhohatcoa(myind);
      tmp=omega*abs(zsc-zg(k));
      d=min(abs(zsc-zg(k)))/panlen(kk);
      if d>dlim
        Unum=Unum+rhohat.'*(Ktarg(tmp,zg(k),zsc,wzp) ...
			    -0.5i*omega*Starg(tmp,awzp));
      else
        a=zinter(kk);
        b=zinter(kk+1);
        nz=nzcoa(myind);
        [LogC,CauC]=wLCinit(a,b,zg(k),zsc,nz,wzp,awzp);
        Unum=Unum+rhohat.'*(KtargClose(tmp,LogC,CauC,zg(k),zsc,wzp) ...
			    -0.5i*omega*StargClose(tmp,LogC,awzp));
      end
    end
    a1(k)=abs(Uref(k)-Unum);
  end
  max(a1(mylist2))
  
%
  disp('List3 starts') 
  disp(['Number of points in list 3 = ', num2str(length(mylist3))])
  for k=mylist3
    Unum=0;
    for kk=1:npanfin
      myind=(kk-1)*16+1:kk*16;
      zsc=zfin(myind);
      wzp=wzpfin(myind);
      awzp=abs(wzp);
      rhohat=rhofin(myind);
      tmp=omega*abs(zsc-zg(k));
      d=min(abs(zsc-zg(k)))/sum(awzp);
      if d>dlim
        Unum=Unum+rhohat.'*(Ktarg(tmp,zg(k),zsc,wzp) ...
			    -0.5i*omega*Starg(tmp,awzp));
      else
        a=zinterfin(kk);
        b=zinterfin(kk+1);
        nz=nzfin(myind);
        [LogC,CauC]=wLCinit(a,b,zg(k),zsc,nz,wzp,awzp);
        Unum=Unum+rhohat.'*(KtargClose(tmp,LogC,CauC,zg(k),zsc,wzp) ...
			    -0.5i*omega*StargClose(tmp,LogC,awzp));
      end
    end
    a1(k)=abs(Uref(k)-Unum);
  end
  dt=cputime-t1;
  disp(['Field evaluation time = ', num2str(dt)])
  
  max(a1(mylist3))
  
% 
  a1(a1<eps)=eps;
  F1=zeros(Ng);
  for k=1:Ng
    F1(1:Ng,k)=log10(a1((k-1)*Ng+(1:Ng)));
  end
%
  figure(2)
  imagesc(xg,yg,F1);      
  colormap(flipud(pink))
  axis xy
  colorbar
  hold on
  plot(real(zsource),imag(zsource),'*','Color',[0 1 0],'MarkerSize',10)
  plot(real([0;zfin;0]),imag([0;zfin;0]),'b')
  %title('${\rm Log}_{10}$ of estimated error in $U(r)$', 'Interpreter','LaTeX')
  xlabel('$x$','Interpreter','LaTeX','FontSize',17)
  ylabel('$y$','Interpreter','LaTeX','FontSize',17)
  axis([-0.1 1.1 -0.53 0.53])
  axis equal

  function iout=Ineval(zg,theta,np)
  iout=zeros(np,1);           % point assumed to be inside
  thetag=abs(angle(zg));
  iout(thetag>theta/2)=1;     % point is outside
  sg=0.5+thetag/theta;
  iout(abs(zg)>sin(pi*sg))=1; % point is outside

  function fieldplot(absa1,z,xg,yg,xylim,ngr,ifgr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=absa1((k-1)*ngr+(1:ngr));
  end
  set(0,'DefaultAxesFontSize',17)
  figure(ifgr)
  imagesc(xg,yg,F1);      
  colormap(jet)
  axis xy
  colorbar
  hold on
  plot(real([0;z;0]),imag([0;z;0]),'Color',[1 1 1])
  xlabel('$x$','Interpreter','LaTeX','FontSize',17)
  ylabel('$y$','Interpreter','LaTeX','FontSize',17)
  axis(xylim)
  axis equal
  drawnow
  
  function M1=MRinit(z,zp,zpp,nz,w,wzp,N)
% *** double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=imag(wzp(m)./(z(m)-z));
  end
  M1(1:N+1:N^2)=w.*imag(zpp./zp)/2;
  M1=M1/pi;
      
  function S=Soperinit(LogC,TMP,zp,awzp,sinterdiff,omega,N)
  S=1i/2*besselh(0,omega*abs(TMP)).*awzp(:,ones(1,N)).';
  myind=find(LogC);
  S(myind)=S(myind)-2*imag(S(myind)).*LogC(myind)/pi;
  tmp=1i/2-(log(omega/2)+0.5772156649015328606)/pi;
  for m=1:N
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    S(m,m)=(tmp-(LogC(m,m)+log(dsd*abs(zp(m))))/pi)*awzp(m);
  end

  function K=Koperinit(LogC,TMP,zp,zpp,wzp,w,omega,N)
  K=zeros(N);
  for m=1:N
    tmp=omega*abs(TMP(:,m));
    K(:,m)=1i/2*tmp.*besselh(1,tmp).*imag(wzp(m)./TMP(:,m));
  end
  K(1:N+1:N^2)=-imag(zpp./zp).*w/2/pi;  
  myind=find(LogC);
  K(myind)=K(myind)-2*imag(K(myind)).*LogC(myind)/pi;
  
  function u=Starg(tmp,awzp)
  u=1i/4*besselh(0,tmp).*awzp;  
  
  function u=Ktarg(tmp,ztarg,z,wzp)
  u=1i/4*tmp.*besselh(1,tmp).*imag(wzp./(ztarg-z));

  function u=StargClose(tmp,LogC,awzp)
  u=besselh(0,tmp).*awzp;
  u=1i/4*(u+2i/pi*(real(u).*LogC));
  
  function u=KtargClose(tmp,LogC,CauC,ztarg,z,wzp)
  u=tmp.*besselh(1,tmp).*imag(wzp./(ztarg-z));
  u=1i/4*(u+2i/pi*(real(u).*LogC+CauC));  
  
  function R=initializeR(theta,omega,Pbc,PWbc,T16,W16,starS,starL,circL)
  [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T16,W16);
  K=-MRinit(z,zp,zpp,nz,w,wzp,96);
  MAT=eye(96)+K;
  R=inv(MAT(starL,starL));
  iter=0;
  myerr=1;
  while myerr>eps
    Rold=R;
    R=SchurBana(Pbc,PWbc,MAT,R,starS,starL,circL);
    myerr=norm(R-Rold,'fro')/norm(R,'fro');
    iter=iter+1;
  end
  for k=1:round(0.1*iter)
    R=SchurBana(Pbc,PWbc,MAT,R,starS,starL,circL);
  end
  
  function Rf=initializeRf(R,theta,omega,PWbc,T16,W16,starS,starL,circL)
  [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T16,W16);
  z2=zlocinit02(theta,T16);
  K=-MRinit(z,zp,zpp,nz,w,wzp,96);
  MAT=eye(96)+K;
%
  floc=f0(z,omega);
  floc2=f0(z2,omega);
  u=floc(17:80);
  v=floc2(17:48);
  Pfbc=u*(v'/(v'*v));
  circS=[1:16 49:64];  
%
  A=SchurBanaRfstar(PWbc,MAT,R,starS,circS,starL,circL);
  B=Pfbc(starS,:);
  C=A*(R(:,circS)*Pfbc(circS,:));
  Rf=R;
  Rf(:,starS)=dlyap(A,B,C);
  myerr=norm(Rf-rot90(Rf,2))/norm(Rf);
  disp(['Error estimate for Rf = ',num2str(myerr)])
  
  function [R,rf,Rstor,rfstor,Kstor,fibstor]=Rcomp(LogC,R,Rf,theta,omega, ...
			T16,W16,Pbc,PWbc,starS,starL,circL,nsub,npan)
  Rstor=zeros(64,64,nsub);
  rfstor=zeros(64,nsub);
  Kstor=zeros(96,96,nsub);
  fibstor=zeros(96,nsub);  
  for level=1:nsub
    [z,zp,zpp,w,wzp,awzp,sidi]=zlocinit(theta,T16,W16,nsub,level,npan);
    floc=f(z,omega);
    TMP=z-z.';
    K=Koperinit(LogC,TMP,zp,zpp,wzp,w,omega,96);
    S=Soperinit(LogC,TMP,zp,awzp,sidi,omega,96);
    K=K-0.5i*omega*S;
    MAT=eye(96)+K;

    K(starL,starL)=zeros(64);
    if level==1
%      R=inv(MAT(starL,starL));
      rf=Rf*floc(starL);
%      rf=R*floc(starL);
    end
    Rstor(:,:,level)=R;  
    rfstor(:,level)=rf;
    Kstor(:,:,level)=K;  
    fibstor(:,level)=floc;
    rf=SchurBanarf(PWbc,MAT,R,rf,floc,starS,starL,circL);
    R=SchurBana(Pbc,PWbc,MAT,R,starS,starL,circL);
  end

  function A=SchurBana(P,PW,K,A,starS,starL,circL)
  circS=[1:16 49:64];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)= PTA*P+PTAU*DVAUIVAP;
  A(circS,circS)= DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;

  function A=SchurBanaRfstar(PW,K,A,starS,circS,starL,circL)
  AU=A*K(starL,circL);
  DVAUIV=(K(circL,circL)-K(circL,starL)*AU)\K(circL,starL);
  A(starS,:)= PW'+PW'*AU*DVAUIV;
  A(circS,:)=-DVAUIV;
  
  function rfout=SchurBanarf(PW,K,A,rf,f,starS,starL,circL)
  circS=[1:16 49:64];
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-K(circL,starL)*AU;
  tmp=DVAU\(f(circL)-K(circL,starL)*rf);
  rfout=zeros(size(rf));
  rfout(starS)=PW'*(rf-AU*tmp);
  rfout(circS)=tmp;
  
  function x=SchurBanaLs(K,A,rhs,starL,circL)
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-K(circL,starL)*AU;
  Arhs=A*rhs(starL);
  x=zeros(size(rhs));
  tmp=DVAU\(rhs(circL)-K(circL,starL)*Arhs);
  x(starL)=Arhs-AU*tmp;
  x(circL)=tmp;
  
  function x=SchurBanaLsrf(K,A,rhs,starL,circL)
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-K(circL,starL)*AU;
  x=zeros(size(rhs));
  tmp=DVAU\(rhs(circL)-K(circL,starL)*rhs(starL));
  x(starL)=rhs(starL)-AU*tmp;
  x(circL)=tmp;
  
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
      y=triu(H(1:it,1:it))\s(1:it);             
      x=fliplr(V(:,1:it))*flipud(y);
      trueres=norm(x+A*(R*x)-b)/bnrm2;
      disp(['GMRES residual         = ',num2str(trueres)])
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

  function M1=MAinit(z,zp,zpp,nz,w,wzp,N)
% *** adjoint of double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=abs(wzp(m))*real(nz./(z(m)-z));
  end
  M1(1:N+1:N^2)=-w.*imag(zpp./zp)/2;      
  M1=M1/pi;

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

  function [z,zp,zpp,nz,w,wzp,awzp,zinter,np]=zinit(theta,sinter, ...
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
  awzp=abs(w.*zp);

  function [z,zp,zpp,w,wzp,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  w=[flipud(w);w];
  sidi=[1;0.5;0.5;0.5;0.5;1]/denom;
  z=zfunc(s,theta);
  z=[conj(flipud(z));z];
  zp=zpfunc(s,theta);
  zp=[-conj(flipud(zp));zp];
  zpp=zppfunc(s,theta);
  zpp=[conj(flipud(zpp));zpp];
  wzp=w.*zp;
  awzp=abs(w.*zp);
  
  function [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T,W)
  s=[T/4+0.25;T/4+0.75;T/2+1.5];
  z=s*exp(-1i*theta/2);	    
  z=[conj(flipud(z));z];	    
  zp=ones(48,1)*exp(-1i*theta/2);
  zp=[-conj(flipud(zp));zp];
  zpp=zeros(48,1);
  zpp=[conj(flipud(zpp));zpp];
  w=[W/4;W/4;W/2];
  w=[flipud(w);w];
  wzp=w.*zp;
  nz=-1i*zp./abs(zp);

  function z=zlocinit02(theta,T)
  s=[T/2+0.5;T/2+1.5];
  z=s*exp(-1i*theta/2);	    
  z=[conj(flipud(z));z];	    
  
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));

  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
  
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));
  
  function zout=difform2(s,ds,theta)
% *** r(s+ds)-r(s) ***
  a=pi*s;
  b=pi*ds;
  d=ds*theta;
  zout=-sin(a).*(sin((b+d)/2).^2+sin((b-d)/2).^2);
  zout=zout+cos(a).*sin(b).*exp(1i*d);
  zout=zout+1i*sin(a).*cos(b).*sin(d);
  zout=exp(1i*theta*(s-0.5)).*zout;
  
  function TMP=TMPinit(z,sinter,sinterdiff,T,theta,npan,N)
  TMP=z(:,ones(1,N))-z(:,ones(1,N)).';
% *** central blocks ***
  for k=1:npan
    myind=(k-1)*16+(1:16);
    tt=(sinter(k+1)+sinter(k))/2;
    dt=sinterdiff(k)/2;
    tmp=difform2(tt,dt*T,theta);
    TMP(myind,myind)=tmp(:,ones(1,16))-tmp(:,ones(1,16)).';
  end
% *** superdiagonal blocks (targets to the left) ***
  for k=2:npan
    myinds=(k-1)*16+(1:16);
    km1=k-1;
    myindt=(km1-1)*16+(1:16);       
    tt=(sinter(k+1)+sinter(k))/2;
    dts=sinterdiff(k)/2;
    dtt=sinterdiff(km1)/2;
    tmps=difform2(tt,dts*T,theta);    
    tmpt=difform2(tt,-dts+dtt*(T-1),theta);    
    TMP(myindt,myinds)=tmpt(:,ones(1,16))-tmps(:,ones(1,16)).';
  end
% *** subdiagonal blocks (targets to the right) ***
  for k=1:npan-1
    myinds=(k-1)*16+(1:16);
    kp1=k+1;
    myindt=(kp1-1)*16+(1:16);       
    tt=(sinter(k+1)+sinter(k))/2;
    dts=sinterdiff(k)/2;
    dtt=sinterdiff(kp1)/2;
    tmps=difform2(tt,dts*T,theta);    
    tmpt=difform2(tt,dts+dtt*(T+1),theta);    
    TMP(myindt,myinds)=tmpt(:,ones(1,16))-tmps(:,ones(1,16)).';
  end

  function M1=LogCinit(sinterdiff,T,W,npan,N,iper)
% *** Corrections to Logarithmic potential log(|tau-z|) ***   
% *** block-tri-diagonal output ***
% *** iper=0,1 (0 is open arc, 1 is closed contour) ***
  M1=zeros(N);
  A=ones(16);
  for k=2:16
    A(:,k)=T.*A(:,k-1);
  end
  if iper==1
    kstart=1;
    kend=npan;  
  else
    kstart=2;
    kend=npan-1;  
  end
% *** central blocks ***
  TMP=-log(abs(T(:,ones(1,16))-T(:,ones(1,16))'));
  TMP(1:17:256)=0;
  TMP=TMP+WfrakLinit(A,0,1,T)./W(:,ones(1,16))';
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    M1(myind,myind)=TMP;
  end
% *** superdiagonal blocks (targets to the left) ***
  for k=kstart:npan
    myinds=(k-1)*16+1:k*16;
    km1=mod(k-2,npan)+1;
    mi=(km1-1)*16+1:km1*16;       
    alpha=sinterdiff(km1)/sinterdiff(k);          
    [TMP,accept,na]=WfrakLinit(A,-1-alpha,alpha,T);
    mi=mi(accept);
    for nj=1:16
      M1(mi,myinds(nj))=-log(abs(T(nj)+1+(1-T(accept))*alpha));       
    end
    M1(mi,myinds)=M1(mi,myinds)+TMP./W(:,ones(1,na))';
  end
% *** subdiagonal blocks (targets to the right) ***
  for k=1:kend
    myinds=(k-1)*16+1:k*16;
    kp1=mod(k,npan)+1;
    mi=(kp1-1)*16+1:kp1*16;       
    alpha=sinterdiff(kp1)/sinterdiff(k);               
    [TMP,accept,na]=WfrakLinit(A,1+alpha,alpha,T);
    mi=mi(accept);
    for nj=1:16
      M1(mi,myinds(nj))=-log(abs(T(nj)-1-(T(accept)+1)*alpha));   
    end
    M1(mi,myinds)=M1(mi,myinds)+TMP./W(:,ones(1,na))';
  end
  if iper==1
    M1=sparse(M1);
  end
  
  function [wcorrL,wcmpC]=wLCinit(a,b,ztg,zsc,nz,wzp,awzp)
% *** ztgtr is target vector in transformed plane ***
  cc=(b-a)/2;
  ztgtr=(ztg-(b+a)/2)/cc;
  zsctr=(zsc-(b+a)/2)/cc;
  A=ones(16);
  for k=2:16
    A(:,k)=zsctr.*A(:,k-1);
  end
  p=zeros(17,1);
  q=zeros(16,1);
  c=(1-(-1).^(1:16))./(1:16);
  p(1)=log((b-ztg)/(a-ztg));
  p111=log((b-ztg)*(a-ztg)/cc^2);
  for k=1:16
    p(k+1)=ztgtr*p(k)+c(k);
  end
  q(1:2:15)=(p111-p(2:2:16))./(1:2:15)';
  q(2:2:16)=(p(1)-p(3:2:17))./(2:2:16)';
  wcorrL=imag(A.'\q*cc.*conj(nz))./awzp-log(abs((zsc-ztg)/cc));  
  wcmpC=imag(A.'\p(1:16)-wzp./(zsc-ztg));

  function [WfrakL,accept,na]=WfrakLinit(A,trans,mscale,T)
% *** T is target vector, sources on canonical interval ***
  accept=1:16;
  T=trans+mscale*T;
  accept=accept(abs(T)<2);
  na=length(accept);
  p=zeros(17,1);
  Q=zeros(16,na);
  c=(1-(-1).^(1:16))./(1:16);
  for j=1:na
    jj=accept(j);
    p(1)=log(abs((1-T(jj))/(1+T(jj))));
    p111=log(abs(1-T(jj)^2));
    for k=1:16
      p(k+1)=T(jj)*p(k)+c(k);
    end
    Q(1:2:15,j)=(p111-p(2:2:16))./(1:2:15)';
    Q(2:2:16,j)=(p(1)-p(3:2:17))./(2:2:16)';
  end
  WfrakL=Q.'/A;
  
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

  function myplot(myerrq,myerrqfin,nsub,k,nsubup,alpha)
  myerrq(myerrq<eps)=eps;
  myerrqfin(myerrqfin<eps)=eps;
  figure(1)
  semilogy(nsub(2:k),myerrq(1:k-1),'ro',...
           nsub(2:k),myerrqfin(1:k-1),'b*')
  hl=legend('$q$ coa','$q$ fin','Location','NorthEast');
  set(hl,'interpreter','LaTeX','FontSize',12)
  axis([0 nsubup 1e-16 1e0])
  title(['Convergence; RCIP; $\alpha=$ ',num2str(alpha,15)], ...
	 'Interpreter','LaTeX')
  xlabel('number of distinct recursion steps $n_{\rm sub}$', ...
	 'Interpreter','LaTeX')
  ylabel('estimated relative error','Interpreter','LaTeX')
%  text(-17,3e-18,'(a)','FontSize',14)
%  text(-17,4e-18,'(b)','FontSize',14)
%  text(-17,4e-18,'(c)','FontSize',14)
  text(-17,4e-18,'(d)','FontSize',14)  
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
