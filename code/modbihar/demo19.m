  function demo19
% ********************************************************
% *** Transmission problem for Helmholtz                 *
% *** RCIP method and Greengard/Lee integral equation    *
% *** Last changed 2017-07-15 by Johan Helsing           *
% ********************************************************
  format long
  format compact
  close all
% *** user specified quantities **********************************
  theta=pi/2;       % corner opening angle                       *  
  omega1=9.701129417644246-2.000374579086419i; % eigenwavenumber *
  ratio=1.5;        % refractive index                           *
  gamma1=1;         % material parameter                         *
  gamma2=ratio^2;   % material parameter                         *
  nsub=26;          % number of levels in recursion              *
  npan=20;          % number of quadrature panels                *
%  ngr=300;          % field evaluation at ngr^2 points           *
  ngr=100;          % field evaluation at ngr^2 points           *
  dlim1=1.1;        % closeness parameter 16-point               *
  dlim2=0.3;        % closeness parameter 32-point               *
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain       *
% ****************************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  Pbc2=blkdiag(Pbc,Pbc);
  PWbc2=blkdiag(PWbc,PWbc);
  T32=Tinit32;
  W32=Winit32;
  IP1632=IPinit1632(T,T32);
  eulmasc=0.5772156649015328606;
  prefac1=prefac1init(eulmasc);
  prefac2=prefac2init(eulmasc);
  alpha=[gamma1;gamma2;gamma1*gamma2;1]/(gamma1+gamma2);
  omega2=ratio*omega1;
  LogCloc=LogCinit([1;0.5;0.5;0.5;0.5;1],T,W,6,96,0);
  R0=initializeR(theta,alpha,Pbc,PWbc,T,W);  
  [xg,yg,zg,ngrtot]=targinit(xylim,ngr);
%
  for kk=1:2
%
% *** Panels, discretization points, and weights ***  
    sinter=linspace(0,1,npan+1)';
    sinterdiff=ones(npan,1)/npan;
    [z,zp,zpp,nz,zinter,wzp,awzp,~,np]=zinit(theta,sinter,sinterdiff, ...
					     T,W,npan);
    [zD,~,~,nzD,~,wzpD,awzpD,~,npD]=zinit(theta,sinter,sinterdiff, ...
					  T32,W32,npan);
%
% *** Setup of various matrices ***
    LogC=LogCinit(sinterdiff,T,W,npan,np,1);
    Absr=TMPinit(z,sinter,sinterdiff,T,theta,npan,np);
    Dnu=Dnuoperinit(Absr,zp,zpp,nz,np);
    Dnup=Dnuprimoperinit(Absr,zp,zpp,nz,np);
    Absr=abs(Absr);
    Koper1   =Koperinit(Absr,Dnup,LogC,awzp,omega1,np);
    Kadjoper1=Koperinit(Absr,Dnu ,LogC,awzp,omega1,np);
    Koper2   =Koperinit(Absr,Dnup,LogC,awzp,omega2,np);
    Kadjoper2=Koperinit(Absr,Dnu ,LogC,awzp,omega2,np);
    Soper21=Soperinit21(Absr,LogC,awzp,omega1,omega2,np);  
    Toper21=Toperinit21(Absr,Dnu,Dnup,LogC,zp,nz,awzp,sinterdiff,omega1, ...
		      omega2,prefac1,prefac2,eulmasc,np);
%
% *** The K_coa^{\circ} matrix is set up ***
    Kcirc=zeros(2*np);
    Kcirc(   1:  np,   1:  np)= alpha(1)*Kadjoper2-alpha(2)*Kadjoper1;
    Kcirc(   1:  np,np+1:2*np)= alpha(3)*Toper21;
    Kcirc(np+1:2*np,   1:  np)=-alpha(4)*Soper21;  
    Kcirc(np+1:2*np,np+1:2*np)=-alpha(2)*Koper2+alpha(1)*Koper1;
    starind=[np-31:np 1:32 2*np-31:2*np np+1:np+32];
    Kcirc(starind,starind)=zeros(128);
%
% *** Recursion for the R matrix ***
    prema=nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg))));
    nse=nsub-prema+1;
    [R,Rstor,Kstor]=Rcomp(theta,omega1,omega2,T,W,Pbc2,PWbc2,R0,LogCloc, ...
			  alpha,prefac1,prefac2,eulmasc,nsub,prema,nse,npan);
%
% *** Finding layer density on coarse grid ***
    Ri=speye(2*np);
    Ri(starind,starind)=inv(R);
    [v,d]=eigs(Ri+Kcirc,1,'sm');
    vtilde=Ri*v;
    disp(['Smallest eigenvalue = ',num2str(abs(d))])
%
% *** Construction of fine grid ***
    [sinterfin,sinterdifffin,npanfin]=panelinit(nse,npan);
    [zfin,~,~,nzfin,zinterfin,wzpfin,awzpfin,~,npfin]= ...
	 zinit(theta,sinterfin,sinterdifffin,T,W,npanfin);
%
% *** Reconstruction of layer density on the fine grid ***
    starL=[17:80 113:176];
    circL=[1:16 81:112 177:192];
    vt=vtilde(starind);
    pts2=16*(nse+2);
    vfinloc=zeros(4*pts2,1);
    PbcL=Poper(IP);
    Pbc2L=blkdiag(PbcL,PbcL);
    for k=nse:-1:1
      Kcirc=Kstor(:,:,k);
      Kcirc(starL,starL)=zeros(128);
      MAT=eye(192)+Kcirc;
      MAT(starL,starL)=inv(Rstor(:,:,k));
      tmp=Pbc2L*vt;
      vt=tmp-Kcirc*(MAT\tmp);
      myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
      vfinloc([myindL 2*pts2+myindL])=vt(circL);
      vt=vt(starL);
    end
    myindL=nse*16+1:(4+nse)*16;
    vfinloc([myindL 2*pts2+myindL])=Rstor(:,:,1)*vt;
    clear Kstor Rstor
    vfin=zeros(2*npfin,1);
    vfin(1:pts2)=vfinloc(pts2+1:2*pts2);
    vfin(pts2+(1:np-64))=vtilde(33:np-32);
    vfin(npfin-pts2+1:npfin)=vfinloc(1:pts2);
    vfin(npfin+1:npfin+pts2)=vfinloc(3*pts2+1:4*pts2);
    vfin(npfin+pts2+(1:np-64))=vtilde(np+33:2*np-32);
    vfin(2*npfin-pts2+1:2*npfin)=vfinloc(2*pts2+1:3*pts2);
    rhofin=vfin(1:npfin);
    mufin=vfin(npfin+1:2*npfin);
%
% *** Upsampling of layer densities ***
    rhohat=v(1:np);
    muhat=v(np+1:2*np);
    rhoD=zeros(npD,1);
    muD=zeros(npD,1);
    for k=1:npan
      rhoD((k-1)*32+(1:32))=IP1632*rhohat((k-1)*16+(1:16));
      muD((k-1)*32+(1:32))=IP1632*muhat((k-1)*16+(1:16));    
    end
%
% *** Field evaluations ***
    if kk==1
      a1=fieldcomp(theta,rhohat,muhat,omega1,omega2,gamma1,gamma2,z, ...
	wzp,awzp,rhoD,muD,zD,nzD,wzpD,awzpD,rhofin,mufin,zfin,nzfin, ...
	zinterfin,wzpfin,awzpfin,zinter,zg,dlim1,dlim2,ngrtot,npan,npanfin);
      fieldplot(a1,z,xg,yg,xylim,ngr)    
      disp('Now computing reference solution')    
      npan=round(1.5*npan);    
    else
      a2=fieldcomp(theta,rhohat,muhat,omega1,omega2,gamma1,gamma2,z, ...
	wzp,awzp,rhoD,muD,zD,nzD,wzpD,awzpD,rhofin,mufin,zfin,nzfin, ...
	zinterfin,wzpfin,awzpfin,zinter,zg,dlim1,dlim2,ngrtot,npan,npanfin);
      errplot(a1,a2,xg,yg,xylim,ngr)    
    end
  end

  function [xg,yg,zg,ngrtot]=targinit(xylim,ngr)
  xg=linspace(xylim(1),xylim(2),ngr);
  yg=linspace(xylim(3),xylim(4),ngr);
  ngrtot=ngr^2;
  zg=zeros(ngrtot,1);
  for k=1:ngr
    zg((k-1)*ngr+(1:ngr))=xg(k)+1i*yg;
  end
  
  function absa=fieldcomp(theta,rho,mu,omega1,omega2,gamma1,gamma2,z, ...
	wzp,awzp,rhoD,muD,zD,nzD,wzpD,awzpD,rhofin,mufin,zfin,nzfin, ...
	zinterfin,wzpfin,awzpfin,zinter,zg,dlim1,dlim2,ngrtot,npan,npanfin)
  disp('Screening starts')
% *** 1 => regular evaluation
% *** 2 => some close evaluation
% *** 3 => some close corner-evaluation
  panlen=zeros(npan,1);
  for k=1:npan
    panlen(k)=sum(awzp((k-1)*16+1:k*16));
  end
  panlenfin=zeros(npanfin,1);
  for k=1:npanfin
    panlenfin(k)=sum(awzpfin((k-1)*16+1:k*16));
  end
  iov=[1 0];           % [outside inside]
  gav=[gamma1 gamma2];
  omv=[omega1 omega2];
  iph=myphase(zg,theta,ngrtot);
  mylist=ones(ngrtot,1);
  for k=1:ngrtot
    for kk=1:npan
      myind=(kk-1)*16+1:kk*16;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim1 
	mylist(k)=mylist(k)+1;  % close evaluation needed
	break
      end
    end
    for kk=[1 npan]
      myind=(kk-1)*16+1:kk*16;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim1 
	mylist(k)=mylist(k)+1;  % close corner-evaluation needed
	break
      end
    end
  end
  mylist1=find(mylist==1)';
  mylist2=find(mylist==2)';
  mylist3=find(mylist==3)';
  targpoints=length(mylist1)+length(mylist2)+length(mylist3);
  disp(['Number of target points = ',num2str(targpoints)])
  a1=zeros(ngrtot,1);
%
  disp(['List1 starts, target points = ',num2str(length(mylist1))])
  for k=mylist1
    a1(k)=regueval(omv(iph(k)),gav(iph(k)),z,zg(k),wzp,awzp,rho,mu);
  end
  disp(['List2 starts, target points = ',num2str(length(mylist2))])
  for k=mylist2
    a1(k)=speceval(omv(iph(k)),gav(iph(k)),z,zinter,zg(k),wzp,awzp, ...
      rho,mu,rhoD,muD,zD,nzD,wzpD,awzpD,dlim1,dlim2,panlen,npan,iov(iph(k)));
  end
  disp(['List3 starts, target points = ',num2str(length(mylist3))])
  for k=mylist3
    a1(k)=specevco(omv(iph(k)),gav(iph(k)),zfin,nzfin,zinterfin,zg(k), ...
	wzpfin,awzpfin,rhofin,mufin,dlim1,panlenfin,npanfin,iov(iph(k)));
  end
%
  absa=abs(a1);
  absa=absa/max(absa);

  function fieldplot(absa1,z,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=absa1((k-1)*ngr+(1:ngr));
  end
  figure(1)
  imagesc(xg,yg,F1);      
  colormap(jet)
  axis xy
  colorbar
  hold on
  plot(real(z),imag(z),'Color',[1 1 1])
  xlabel('$x$','Interpreter','LaTeX')
  ylabel('$y$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  drawnow
  
  function errplot(absa1,absa2,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=abs(absa1((k-1)*ngr+(1:ngr))-absa2((k-1)*ngr+(1:ngr)));
  end
  F1=log10(F1);
  maxa_err=max(max(F1));
  disp(['max field error = ',num2str(max(max(F1)))])
  figure(2)
  imagesc(xg,yg,F1,[log10(eps) maxa_err]);      
  colormap(flipud(pink(256)))
  axis xy
  colorbar
  xlabel('$x$','Interpreter','LaTeX')
  ylabel('$y$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  
  function a1=regueval(omega,gamma,z,zg,wzp,awzp,rho,mu)
  tmp=omega*abs(z-zg);
  a1=rho.'*Starg(tmp,awzp)+gamma*(mu.'*Ktarg(tmp,zg,z,wzp));

  function a1=speceval(omega,gamma,z,zinter,zg,wzp,awzp,rho,mu,rhoD,muD, ...
		       zD,nzD,wzpD,awzpD,dlim1,dlim2,panlen,npan,io)
  a1=0;
  for k=1:npan
    myind=(k-1)*16+(1:16);
    zsc=z(myind);
    wzpsc=wzp(myind);
    awzpsc=awzp(myind);
    rhosc=rho(myind);
    musc=mu(myind);      
    tmp=omega*abs(zsc-zg);
    d=min(abs(zsc-zg))/panlen(k);
    if d>dlim1
      a1=a1+rhosc.'*Starg(tmp,awzpsc) ...
	   +gamma*(musc.'*Ktarg(tmp,zg,zsc,wzpsc));
    else                                              % upsampling used
      myindD=(k-1)*32+(1:32);
      zsc=zD(myindD);
      wzpsc=wzpD(myindD);
      awzpsc=awzpD(myindD);
      rhosc=rhoD(myindD);
      musc=muD(myindD);      
      tmp=omega*abs(zsc-zg);
      d=min(abs(zsc-zg))/panlen(k);
      if d>dlim2                              
	a1=a1+rhosc.'*Starg(tmp,awzpsc) ...
	   +gamma*(musc.'*Ktarg(tmp,zg,zsc,wzpsc));
      else
	a=zinter(k);
	b=zinter(k+1);
	nzsc=nzD(myindD);
	[LogC,CauC]=wLCinit(a,b,zg,zsc,nzsc,wzpsc,awzpsc,io);
	a1=a1+rhosc.'*StargClose(tmp,LogC,awzpsc) ...
	   +gamma*(musc.'*KtargClose(tmp,LogC,CauC,zg,zsc,wzpsc));
      end
    end
  end

  function a1=specevco(omega,gamma,z,nz,zinter,zg,wzp,awzp,rho,mu, ...
		       dlim1,panlen,npan,io)
  a1=0;
  for k=1:npan
    myind=(k-1)*16+(1:16);
    zsc=z(myind);
    wzpsc=wzp(myind);
    awzpsc=awzp(myind);
    rhosc=rho(myind);
    musc=mu(myind);      
    tmp=omega*abs(zsc-zg);
    d=min(abs(zsc-zg))/panlen(k);
    if d>dlim1
      a1=a1+rhosc.'*Starg(tmp,awzpsc) ...
	   +gamma*(musc.'*Ktarg(tmp,zg,zsc,wzpsc));
    else
      a=zinter(k);
      b=zinter(k+1);
      nzsc=nz(myind);
      [LogC,CauC]=wLCinit(a,b,zg,zsc,nzsc,wzpsc,awzpsc,io);
      a1=a1+rhosc.'*StargClose(tmp,LogC,awzpsc) ...
	 +gamma*(musc.'*KtargClose(tmp,LogC,CauC,zg,zsc,wzpsc));
    end
  end
  
  function iout=myphase(zg,theta,np)
  iout=2*ones(np,1);          % point assumed to be in phase 2
  thetag=abs(angle(zg));
  iout(thetag>theta/2)=1;     % point was in phase 1
  sg=0.5+thetag/theta;
  iout(abs(zg)>sin(pi*sg))=1; % point was in phase 1
  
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

  function R=initializeR(theta,alpha,Pbc,PWbc,T,W)
  [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T,W);
  starL=17:80;
  circL=[1:16 81:96];
  starS=17:48;
  circS=[1:16 49:64];
  MAT=eye(96)+(alpha(1)-alpha(2))*MAinit(z,zp,zpp,nz,w,wzp,96);
  R11=inv(MAT(starL,starL));
  iter=0;
  myerr=1;
  while myerr>eps
    Rold=R11;
    R11=SchurBana(Pbc,PWbc,MAT,R11,starL,circL,starS,circS);
    myerr=norm(R11-Rold,'fro')/norm(R11,'fro');
    iter=iter+1;
  end
  disp(['Fixed point iterations R11 = ',num2str(iter)])
  MAT=eye(96)-(alpha(1)-alpha(2))*MRinit(z,zp,zpp,w,wzp,96);  
  R22=inv(MAT(starL,starL));
  iter=0;
  myerr=1;
  while myerr>eps
    Rold=R22;
    R22=SchurBana(Pbc,PWbc,MAT,R22,starL,circL,starS,circS);
    myerr=norm(R22-Rold,'fro')/norm(R22,'fro');
    iter=iter+1;
  end
  disp(['Fixed point iterations R22 = ',num2str(iter)])
  R=blkdiag(R11,R22);
  
  function [R,Rstor,Kstor]=Rcomp(theta,omega1,omega2,T,W,Pbc,PWbc, ...
		R,LogC,alpha,prefac1,prefac2,eulmasc,nsub,prema,nse,npan)
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
  starS=[17:48 81:112];
  circS=[1:16 49:80 113:128];
  Rstor=zeros(128,128,nse);
  Kstor=zeros(192,192,nse);
  for level=1:nsub
    [z,zp,zpp,nz,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan);
    Absr=z(:,ones(1,96))-z(:,ones(1,96)).';
    Dnu=Dnuoperinit(Absr,zp,zpp,nz,96);
    Dnup=Dnuprimoperinit(Absr,zp,zpp,nz,96);
    Absr=abs(Absr);
    Koper1   =Koperinit(Absr,Dnup,LogC,awzp,omega1,96);
    Kadjoper1=Koperinit(Absr,Dnu ,LogC,awzp,omega1,96);
    Koper2   =Koperinit(Absr,Dnup,LogC,awzp,omega2,96);
    Kadjoper2=Koperinit(Absr,Dnu ,LogC,awzp,omega2,96);
    Soper21=Soperinit21(Absr,LogC,awzp,omega1,omega2,96);  
    Toper21=Toperinit21(Absr,Dnu,Dnup,LogC,zp,nz,awzp,sidi,omega1, ...
			omega2,prefac1,prefac2,eulmasc,96);
    K=zeros(192);
    K( 1: 96, 1: 96)= alpha(1)*Kadjoper2-alpha(2)*Kadjoper1;
    K( 1: 96,97:192)= alpha(3)*Toper21; 
    K(97:192, 1: 96)=-alpha(4)*Soper21; 
    K(97:192,97:192)=-alpha(2)*Koper2+alpha(1)*Koper1;
    if level >= prema
      Kstor(:,:,level-prema+1)=K;
      Rstor(:,:,level-prema+1)=R;
    end
    MAT=eye(192)+K;
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL,starS,circS);
  end
  
  function A=SchurBana(P,PW,K,A,starL,circL,starS,circS)
% *** from demo11b.m ***
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)=PTA*P+PTAU*DVAUIVAP;
  A(circS,circS)=DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;

  function [z,zp,zpp,nz,w,wzp]=zlocinit0(theta,T,W)
  s=[T/4+0.25;T/4+0.75;T/2+1.5];
  z=s*exp(-1i*theta/2);	    
  z=[conj(flipud(z));z];	    
  zp=ones(48,1)*exp(-1i*theta/2);
  zp=[-conj(flipud(zp));zp];
  zpp=zeros(48,1);
  zpp=[conj(flipud(zpp));zpp];
  nz=-1i*zp./abs(zp);
  w=[W/4;W/4;W/2];
  w=[flipud(w);w];
  wzp=w.*zp;
  
  function [z,zp,zpp,nz,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan)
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
  nz=-1i*zp./abs(zp);
%  wzp=w.*zp;
  awzp=abs(w.*zp);

  function [z,zp,zpp,nz,zinter,wzp,awzp,s,np]=zinit(theta,sinter, ...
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

  function zout=difform(s,ds,theta)
% *** r(s+ds)-r(s) ***
  a=pi*s;
  b=pi*ds;
  d=ds*theta;
  zout=-sin(a).*(sin((b+d)/2).^2+sin((b-d)/2).^2);
  zout=zout+cos(a).*sin(b).*exp(1i*d);
  zout=zout+1i*sin(a).*cos(b).*sin(d);
  zout=exp(1i*theta*(s-0.5)).*zout;
  
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));

  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
  
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));

  function u=Starg(tmp,awzp)
  u=1i/4*besselh(0,tmp).*awzp;  

  function u=StargClose(tmp,LogC,awzp)
  u1=   besselj(0,tmp).*awzp;
  u2=1i*bessely(0,tmp).*awzp;
  u=1i/4*(u1+u2+2i/pi*(u1.*LogC));
  
  function K=Koperinit(Absr,Dnup,LogC,awzp,omega,np)
  TMP=omega*Absr;
  K1=1i/2*TMP.*besselj(1,TMP);
  K2=-1/2*TMP.*bessely(1,TMP);
  K1(1:np+1:np^2)=0;  
  K2(1:np+1:np^2)=1/pi;  
  myind=find(LogC);
  K=K1+K2;
  K(myind)=K(myind)+2i/pi*K1(myind).*LogC(myind);
  K=K.*Dnup.*awzp(:,ones(1,np)).';

  function u=Ktarg(tmp,ztarg,z,wzp)
  u=1i/4*tmp.*besselh(1,tmp).*imag(wzp./(ztarg-z));

  function u=KtargClose(tmp,LogC,CauC,ztarg,z,wzp)
  u1=   tmp.*besselj(1,tmp).*imag(wzp./(ztarg-z));
  u2=1i*tmp.*bessely(1,tmp).*imag(wzp./(ztarg-z));
  u=1i/4*(u1+u2+2i/pi*(u1.*LogC+CauC));  
  
  function S=Soperinit21(Absr,LogC,awzp,omega1,omega2,np)
  S1=1i/2*(besselj(0,omega2*Absr)-besselj(0,omega1*Absr));
  S2=-1/2*(bessely(0,omega2*Absr)-bessely(0,omega1*Absr));
  S1(1:np+1:np^2)=0;
  S2(1:np+1:np^2)=-log(omega2/omega1)/pi;
  myind=find(LogC);
  S=S1+S2;
  S(myind)=S(myind)+2i/pi*S1(myind).*LogC(myind);
  S=S.*awzp(:,ones(1,np)).';

  function T=Toperinit21(Absr,Dnu,Dnup,LogC,zp,nz,awzp,sinterdiff, ...
			 omega1,omega2,prefac1,prefac2,eulmasc,np)
  Ta1=1i/2*(omega2*besselj(1,omega2*Absr)- ...
	    omega1*besselj(1,omega1*Absr))./Absr;  
  Ta2=-1/2*my21bessy1(Absr,omega1,omega2,prefac1)./Absr;  
  Ta1(1:np+1:np^2)= (omega2^2-omega1^2)*1i/4;
  Ta2(1:np+1:np^2)=-(omega2^2*(log(omega2/2)+eulmasc-0.5)- ...
		     omega1^2*(log(omega1/2)+eulmasc-0.5))/pi/2;
  myind=find(LogC);  
  Ta=Ta1+Ta2;
  Ta(myind)=Ta(myind)+2i/pi*Ta1(myind).*LogC(myind);
  for m=1:np
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    Ta(m,m)=Ta(m,m)-(omega2^2-omega1^2)*log(dsd*abs(zp(m)))/2/pi;
  end
  Tb1=1i/2*(omega2^2*besselj(2,omega2*Absr)- ...
	    omega1^2*besselj(2,omega1*Absr));
  Tb2=-1/2*my21bessy2(Absr,omega1,omega2,prefac2);
  Tb1(1:np+1:np^2)=0;
  Tb2(1:np+1:np^2)=0;  
  myind=find(LogC);
  Tb=Tb1+Tb2;
  Tb(myind)=Tb(myind)+2i/pi*Tb1(myind).*LogC(myind);
  T=(Ta.*real(nz*nz')+Absr.^2.*Tb.*Dnu.*Dnup).*awzp(:,ones(1,np)).';

  function Y21=my21bessy1(Absr,omega1,omega2,prefac)
  Y21=zeros(size(Absr));
  maxo=max(abs(omega1),max(omega2));
  rgind=find(maxo*Absr >  0.1);
  spind=find(maxo*Absr <= 0.1);
  Absr1=omega1*Absr;
  Absr2=omega2*Absr;
  Y21(rgind)=omega2*bessely(1,Absr2(rgind))-omega1*bessely(1,Absr1(rgind));
  for k=spind'
    Y21(k)=omega2*bessy1sb(Absr2(k),prefac)-omega1*bessy1sb(Absr1(k),prefac);
  end

  function Y21=my21bessy2(Absr,omega1,omega2,prefac)
  Y21=zeros(size(Absr));
  maxo=max(abs(omega1),max(omega2));
  rgind=find(maxo*Absr >  0.1);
  spind=find(maxo*Absr <= 0.1);
  Absr1=omega1*Absr;
  Absr2=omega2*Absr;
  Y21(rgind)=omega2^2*bessely(2,Absr2(rgind)) ...
            -omega1^2*bessely(2,Absr1(rgind));
  for k=spind'
    Y21(k)=omega2^2*bessy2sb(Absr2(k),prefac) ...
	  -omega1^2*bessy2sb(Absr1(k),prefac);
  end  
  
  function Y1=bessy1sb(x,prefac)
% *** Wolfram function 03.03.06.0005.01 ***
% *** most singular term -2/pi/x removed ***
  Y1=2/pi*besselj(1,x)*log(x/2)+(x/2).^(1:2:31)*prefac;

  function Y2=bessy2sb(x,prefac)
% *** Wolfram function 03.03.06.0005.01 ***
% *** most singular term -4/pi/x^2 removed ***
  Y2=2/pi*besselj(2,x)*log(x/2)-1/pi+(x/2).^(2:2:32)*prefac;

  function Dnu=Dnuoperinit(Sr,zp,zpp,nz,np)
  Dnu=-real(nz(:,ones(1,np))./Sr);
  Dnu(1:np+1:np^2)=-imag(zpp./zp)./abs(zp)/2;

  function Dnup=Dnuprimoperinit(Sr,zp,zpp,nz,np)
  Dnup=real(nz(:,ones(1,np)).'./Sr);
  Dnup(1:np+1:np^2)=-imag(zpp./zp)./abs(zp)/2;

  function M1=MAinit(z,zp,zpp,nz,w,wzp,N)
% *** adjoint of double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=abs(wzp(m))*real(nz./(z(m)-z));
  end
  M1(1:N+1:N^2)=-w.*imag(zpp./zp)/2;      
  M1=M1/pi;
  
  function M1=MRinit(z,zp,zpp,w,wzp,N)
% *** double layer potential ***   
  M1=zeros(N);
  for m=1:N
    M1(:,m)=imag(wzp(m)./(z(m)-z));
  end
  M1(1:N+1:N^2)=w.*imag(zpp./zp)/2;
  M1=M1/pi;
  
  function TMP=TMPinit(z,sinter,sinterdiff,T,theta,npan,np)
  TMP=z(:,ones(1,np))-z(:,ones(1,np)).';
% *** central blocks ***
  for k=1:npan
    myind=(k-1)*16+(1:16);
    tt=(sinter(k+1)+sinter(k))/2;
    dt=sinterdiff(k)/2;
    tmp=difform(tt,dt*T,theta);
    TMP(myind,myind)=tmp(:,ones(1,16))-tmp(:,ones(1,16)).';
  end
% *** superdiagonal blocks (targets to the left) ***
  for k=2:npan
    myinds=(k-1)*16+(1:16);
    km1=mod(k-2,npan)+1; %  km1=k-1;
    myindt=(km1-1)*16+(1:16);       
    tt=(sinter(k+1)+sinter(k))/2;
    dts=sinterdiff(k)/2;
    dtt=sinterdiff(km1)/2;
    tmps=difform(tt,dts*T,theta);    
    tmpt=difform(tt,-dts+dtt*(T-1),theta);    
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
    tmps=difform(tt,dts*T,theta);    
    tmpt=difform(tt,dts+dtt*(T+1),theta);    
    TMP(myindt,myinds)=tmpt(:,ones(1,16))-tmps(:,ones(1,16)).';
  end
  
  function M1=LogCinit(sinterdiff,T,W,npan,N,iper)
% *** excluding diagonal entries ***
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

  function [wcorrL,wcmpC]=wLCinit(a,b,ztg,zsc,nz,wzp,awzp,io)
% *** ztgtr is target vector in transformed plane ***
  Ng=length(zsc);
  cc=(b-a)/2;
  ztgtr=(ztg-(b+a)/2)/cc;
  zsctr=(zsc-(b+a)/2)/cc;
  A=ones(Ng);
  for k=2:Ng
    A(:,k)=zsctr.*A(:,k-1);
  end
  p=zeros(Ng+1,1);
  q=zeros(Ng,1);
  c=(1-(-1).^(1:Ng))./(1:Ng);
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
  p111=upp+loo;    
  for k=1:Ng
    p(k+1)=ztgtr*p(k)+c(k);
  end
  q(1:2:Ng-1)=(p111-p(2:2:Ng))./(1:2:Ng-1)';
  q(2:2:Ng)=(p(1)-p(3:2:Ng+1))./(2:2:Ng)';
  wcorrL=imag(A.'\q*cc.*conj(nz))./awzp-log(abs((zsc-ztg)/cc));  
  wcmpC=imag(A.'\p(1:Ng)-wzp./(zsc-ztg));
  
  function [WfrakL,accept,na]=WfrakLinit(A,trans,mscale,T)
% *** T is target vector, sources on canonical interval ***
  accept=1:16;
  T=trans+mscale*T;
  accept=accept(abs(T)<2);
  na=length(accept);
  p=zeros(1,17);
  Q=zeros(16,na);
  c=(1-(-1).^(1:16))./(1:16);
  for j=1:na
    jj=accept(j);
    p(1)=log(abs((1-T(jj))/(1+T(jj))));
    p111=log(abs(1-T(jj)^2));
    for k=1:16
      p(k+1)=T(jj)*p(k)+c(k);
    end
    Q(1:2:15,j)=(p111-p(2:2:16))./(1:2:15);
    Q(2:2:16,j)=(p(1)-p(3:2:17))./(2:2:16);
  end
  WfrakL=Q.'/A;
  
  function prefac=prefac1init(eulmasc)
  prefac=zeros(16,1);
  prefac(1)=1-2*eulmasc;
  f1=1;
  f2=2;
  for k=1:15
    mypsi=+1/(k+1)+2*((1./(k:-1:1))*ones(k,1)-eulmasc);
    prefac(k+1)=(-1)^k*mypsi/f1/f2;
    f1=f1*(k+1);
    f2=f2*(k+2);
  end
  prefac=-prefac/pi;

  function prefac=prefac2init(eulmasc)
  prefac=zeros(16,1);
  prefac(1)=0.75-eulmasc;
  f1=1;
  f2=6;
  for k=1:15
    mypsi=1/(k+2)+1/(k+1)+2*((1./(k:-1:1))*ones(k,1)-eulmasc);
    prefac(k+1)=(-1)^k*mypsi/f1/f2;
    f1=f1*(k+1);
    f2=f2*(k+3);
  end
  prefac=-prefac/pi;
  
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

  function IP=IPinit1632(T16,T32)
  A=ones(16);
  AA=ones(32,16);
  for k=2:16
    A(:,k)=A(:,k-1).*T16;
    AA(:,k)=AA(:,k-1).*T32;         
  end
  IP=AA/A;
  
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

  function T=Tinit32
% *** 32-point Gauss-Legendre nodes ***  
  T=zeros(32,1);
  T( 1)=-0.997263861849481563544981128665040727;
  T( 2)=-0.985611511545268335400175044630901979;
  T( 3)=-0.964762255587506430773811928118274960;
  T( 4)=-0.934906075937739689170919134835409326;
  T( 5)=-0.896321155766052123965307243719212268;
  T( 6)=-0.849367613732569970133693004967742539;
  T( 7)=-0.794483795967942406963097298970428902;
  T( 8)=-0.732182118740289680387426665091267147;
  T( 9)=-0.663044266930215200975115168663238369;
  T(10)=-0.587715757240762329040745476401826858;
  T(11)=-0.506899908932229390023747474377821230;
  T(12)=-0.421351276130635345364119436172426478;
  T(13)=-0.331868602282127649779916805730187996;
  T(14)=-0.239287362252137074544603209165501521;
  T(15)=-0.144471961582796493485186373598810652;
  T(16)=-0.0483076656877383162348125704405021637;
  T(17)= 0.0483076656877383162348125704405021637;
  T(18)= 0.144471961582796493485186373598810652;
  T(19)= 0.239287362252137074544603209165501521;
  T(20)= 0.331868602282127649779916805730187996;
  T(21)= 0.421351276130635345364119436172426478;
  T(22)= 0.506899908932229390023747474377821230;
  T(23)= 0.587715757240762329040745476401826858;
  T(24)= 0.663044266930215200975115168663238369;
  T(25)= 0.732182118740289680387426665091267147;
  T(26)= 0.794483795967942406963097298970428902;
  T(27)= 0.849367613732569970133693004967742539;
  T(28)= 0.896321155766052123965307243719212268;
  T(29)= 0.934906075937739689170919134835409326;
  T(30)= 0.964762255587506430773811928118274960;
  T(31)= 0.985611511545268335400175044630901979;
  T(32)= 0.997263861849481563544981128665040727;
 
  function W=Winit32
% *** 32-point Gauss-Legendre nodes ***  
  W=zeros(32,1);
  W( 1)=0.00701861000947009660040706373885318251;
  W( 2)=0.0162743947309056706051705622063866182;
  W( 3)=0.0253920653092620594557525897892240293;
  W( 4)=0.0342738629130214331026877322523727070;
  W( 5)=0.0428358980222266806568786466061255285;
  W( 6)=0.0509980592623761761961632446895216953;
  W( 7)=0.0586840934785355471452836373001708868;
  W( 8)=0.0658222227763618468376500637069387729;
  W( 9)=0.0723457941088485062253993564784877916;
  W(10)=0.0781938957870703064717409188283066710;
  W(11)=0.0833119242269467552221990746043486115;
  W(12)=0.0876520930044038111427714627518022875;
  W(13)=0.0911738786957638847128685771116370625;
  W(14)=0.093844399080804565639180237668117260;
  W(15)=0.0956387200792748594190820022041311006;
  W(16)=0.0965400885147278005667648300635757947;
  W(17)=0.0965400885147278005667648300635757947;
  W(18)=0.0956387200792748594190820022041311006;
  W(19)=0.093844399080804565639180237668117260;
  W(20)=0.0911738786957638847128685771116370625;
  W(21)=0.0876520930044038111427714627518022875;
  W(22)=0.0833119242269467552221990746043486115;
  W(23)=0.0781938957870703064717409188283066710;
  W(24)=0.0723457941088485062253993564784877916;
  W(25)=0.0658222227763618468376500637069387729;
  W(26)=0.0586840934785355471452836373001708868;
  W(27)=0.0509980592623761761961632446895216953;
  W(28)=0.0428358980222266806568786466061255285;
  W(29)=0.0342738629130214331026877322523727070;
  W(30)=0.0253920653092620594557525897892240293;
  W(31)=0.0162743947309056706051705622063866182;
  W(32)=0.00701861000947009660040706373885318251;
   
