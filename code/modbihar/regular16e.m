  function regular16e
% **************************************************
% *** taking out smooth blocks from Rcomp          *
% *** stable recursions in both directions         *
% *** Dirichlet problem of the biharmonic          * 
% *** equation on a curve with corners             *
% *** refined coarse mesh and field evaluation     *
% *** Last changed 2017-09-02 by Shidong Jiang     *
%
% *** try to use integration by parts for evaluation
% *** integration by parts for K1, K1z, and K2z
%
% on top of regular16c.m    
% change 16 to arbitrary Ng
% change 2 to arbitrary ni
% added closeeval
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
  ifun=2;          % Shidong's case number
  theta=1.0*pi/2;      % corner opening angle
  npan0=26;        % number of un-refined coarse panels
  nsub=100         % number of subdivisions
  asymp=0;         % see explanation above
  iref=0;          % Coarse mesh refinement towards corner vertex
  dlim1=1.5;       % closeness parameter for 16-point quadrature
  ngr=300;         % field evaluation at ngr^2 points
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain
% ****************************************************************
  Ng=16;
  [T,W,~,~]=legeexps(Ng);
%  T=Tinit16;
%  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  Pbc2=blkdiag(Pbc,Pbc);
  PWbc2=blkdiag(PWbc,PWbc);
%
% *** Panels, points, and weights ***
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  [z,zp,nz,wzp,kappa,awzp,zinter,np,s]=zinit(theta,sinter,sinterdiff,T,W,npan);
  ntot=2*np;
  [xg,yg,zg,ngrtot]=targinit(xylim,ngr);
%
% *** The M_coa^{\circ} and K_coa^{\circ} matrices are set up ***
  Mcirc=MKmatinit(z,nz,wzp,kappa,awzp,np);
  starind=[np-2*Ng+1:np 1:2*Ng 2*np-2*Ng+1:2*np np+1:np+2*Ng];
  myind1=[np-2*Ng+1:np 2*np-2*Ng+1:2*np ];
  myind2=[1:2*Ng np+1:np+2*Ng];
  Mcirc(myind1,myind2)=zeros(4*Ng);
  Mcirc(myind2,myind1)=zeros(4*Ng);  
%
% *** Construct the right hand side ***
  [g,gx,gy]=testfun(real(z),imag(z),ifun);
  gn=(gx.*imag(zp)-gy.*real(zp))./abs(zp);
  rhs=2*[g;gn];  
%  
% *** Recursion for the R matrix ***
  starL=[Ng+1:5*Ng 7*Ng+1:11*Ng];
  circL=[1:Ng 5*Ng+1:7*Ng 11*Ng+1:12*Ng];
  if asymp==1
    prema=2;
  else
    prema=min(nsub-ceil(log2(sum(awzp(1:Ng))/min(abs(zg)))),nsub);
  end
  nse=nsub-prema+1;
  disp(['nse = ',num2str(nse)])
  [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc2,PWbc2,nsub,prema,nse,npan0, ...
			iref,starL,circL);
  RG=speye(ntot);
  RG(starind,starind)=R;  
%
% *** Solving main linear system ***
  [rhotilde,iter]=myGMRESR(Mcirc,RG,rhs,ntot,100,2*eps);
  disp(['GMRES iter RCIP = ',num2str(iter)])
%
% *** Construction of fine grid ***
  [sinterfin,sinterdifffin,npanfin]=panelinit(nse+iref,npan0);
  [zfin,zpfin,nzfin,wzpfin,kappafin,awzpfin,zinterfin,npfin,sfin]= ...
      zinit(theta,sinterfin,sinterdifffin,T,W,npanfin);
%
% *** Reconstruction of layer density on the fine grid ***
  rhot=rhotilde(starind);
  pts2=Ng*(nse+2);
  rhofinloc=zeros(4*pts2,1);
  PbcL=Poper(IP);
  Pbc2L=blkdiag(PbcL,PbcL);
  for k=nse:-1:1
    Kcirc=Kstor(:,:,k);
    Kcirc(starL,starL)=zeros(8*Ng);
    MAT=eye(12*Ng)+Kcirc;
    tmp=Pbc2L*rhot;
    rhot=tmp-Kcirc*SchurBanaLs(MAT,Rstor(:,:,k),starL,circL,tmp);
    myindL=[pts2-(k+2)*Ng+(1:Ng) pts2+(k+1)*Ng+(1:Ng)];
    rhofinloc([myindL 2*pts2+myindL])=rhot(circL);
    rhot=rhot(starL);
  end
  myindL=nse*Ng+1:(4+nse)*Ng;
  rhofinloc([myindL 2*pts2+myindL])=Rstor(:,:,1)*rhot;
%  clear Kstor Rstor
  rhofin=zeros(2*npfin,1);
  rhofin(1:pts2)=rhofinloc(pts2+1:2*pts2);
  rhofin(pts2+(1:np-4*Ng))=rhotilde(2*Ng+1:np-2*Ng);
  rhofin(npfin-pts2+1:npfin)=rhofinloc(1:pts2);
  rhofin(npfin+1:npfin+pts2)=rhofinloc(3*pts2+1:4*pts2);
  rhofin(npfin+pts2+(1:np-4*Ng))=rhotilde(np+2*Ng+1:2*np-2*Ng);
  rhofin(2*npfin-pts2+1:2*npfin)=rhofinloc(2*pts2+1:3*pts2);
  rho1fin=rhofin(1:npfin);
  rho2fin=rhofin(npfin+1:2*npfin);
%
% *** Zoom of layer densities close to corner ***
  if asymp==1
    figure(1)
% *** note that points 1:32 must be omitted. They are not rho, but rhohat
    myind=2*Ng+1:npfin/2;
    loglog(sfin(myind),abs(rho1fin(myind)),'b.', ...
	   sfin(myind),abs(rho2fin(myind)),'r.')
    title('Reconstruction of $\rho$ to the right of the corner', ...
	  'Interpreter','LaTeX')
    grid on
    xlabel('distance to corner','Interpreter','LaTeX')
    hl=legend('$|\rho_1|$','$|\rho_2|$','Location','NorthEast');
    set(hl,'Interpreter','LaTeX','FontSize',12)
    drawnow
  end
%
  rhohat=RG*rhotilde;
  rho1=rhohat(1:np);
  rho2=rhohat(np+1:2*np);

% compute rho1 at s=sinter(2) and s=sinter(npan-1)
  U=legepols(T,Ng-1);

  D=legediff(Ng);
% D is the spectral differentiation matrix for Legendre expansions
  D=U*D*inv(U);
  
  if 1==2,
  k=15;
  y=T.^k;
  y1=D*y;
  norm(y1-k*T.^(k-1))/norm(k*T.^(k-1))
  pause
  end
  
% calculate the derivative of rho1 with respect to arclength
  rho1p=zeros(np,1);
  rho2p=zeros(np,1);
  for k=2:npan-1,
    sdif=sinterdiff(k)/2;
    myind=(k-1)*Ng+(1:Ng);
    rho1s=rho1(myind);
    rho1p(myind)=D*rho1s/sdif;
    rho2s=rho2(myind);
    rho2p(myind)=D*rho2s/sdif;
  end

  rho1p=rho1p./abs(zp);
  rho2p=rho2p./abs(zp);

  rho1pfin=zeros(npfin,1);
  rho2pfin=zeros(npfin,1);
  for k=2:npanfin-1,
    sdif=sinterdifffin(k)/2;
    myind=(k-1)*Ng+(1:Ng);
    rho1s=rho1fin(myind);
    rho1pfin(myind)=D*rho1s/sdif;
    rho2s=rho2fin(myind);
    rho2pfin(myind)=D*rho2s/sdif;
  end

  rho1pfin=rho1pfin./abs(zpfin);
  rho2pfin=rho2pfin./abs(zpfin);
  
  U=inv(U);

  ni=2;
  ind=ni*Ng+1:(ni+1)*Ng;
  rho1a=sum(U*flipud(rho1(ind)));
  rho2a=sum(U*flipud(rho2(ind)));

  rho1afin=sum(U*flipud(rho1fin(ind)));
  rho2afin=sum(U*flipud(rho2fin(ind)))

  ind=((ni+1)*Ng-1:-1:ni*Ng);
  rho1b=sum(U*rho1(np-ind));
  rho2b=sum(U*rho2(np-ind));

  rho1bfin=sum(U*rho1fin(npfin-ind));
  rho2bfin=sum(U*rho2fin(npfin-ind))

  za=zfunc(sinter(ni+1),theta);
  zpa=zpfunc(sinter(ni+1),theta);
  nza=-1i*zpa/abs(zpa);

  zb=zfunc(sinter(npan-ni+1),theta);
  zpb=zpfunc(sinter(npan-ni+1),theta);
  nzb=-1i*zpb/abs(zpb);

  zafin=zfunc(sinterfin(ni+1),theta);
  zpafin=zpfunc(sinterfin(ni+1),theta);
  nzafin=-1i*zpafin/abs(zpafin);

  zbfin=zfunc(sinterfin(npanfin-ni+1),theta);
  zpbfin=zpfunc(sinterfin(npanfin-ni+1),theta);
  nzbfin=-1i*zpbfin/abs(zpbfin);

%
  [uref,uxref,uyref]=testfun(real(zg),imag(zg),ifun); % reference solution
  uzref=uxref+1i*uyref;
  iout=Ineval(zg,theta,ngrtot);
  [u,uz]=fieldcomp(rho1,rho2,z,nz,wzp,awzp,kappa,zinter,rho1fin,rho2fin,zfin, ...
	 nzfin,wzpfin,awzpfin,kappafin,zinterfin,zg,dlim1,ngrtot,iout, ...
	 npan,npanfin,za,nza,zb,nzb,rho1a,rho2a,rho1b,rho2b,rho1p,rho2p, ...
         zafin,nzafin,zbfin,nzbfin,rho1afin,rho2afin,rho1bfin,rho2bfin, ...
	 rho1pfin,rho2pfin,Ng,ni,s,sfin,theta);
%  fieldplot(u,uz,z,xg,yg,xylim,ngr)    
  errplot((1-iout).*u,(1-iout).*uref,(1-iout).*uz,(1-iout).*uzref, ...
	  xg,yg,xylim,ngr)
%
% find the maximum distance from points with large errors to the boundary
  ind=find(abs((1-iout).*(u-uref))>1e-13);
  ntmp=length(ind);
  disp(['# of points with potential error greater than 1e-13 = ',num2str(ntmp)])
  dmax=0;
  for i=ind',
      [d,id]=min(abs(zg(i)-zfin));
      if d>dmax,
          dmax=d;
      end
  end
  if dmax >0,
    figure(6)
    plot(real(z),imag(z),'b',real(zg(ind)),imag(zg(ind)),'r*',real(zinter),imag(zinter),'g.')
    disp(['the maximum distance from these points to the boundary is ',num2str(dmax)])
  end

% find the maximum distance from points with large gradient errors to the boundary
  ind=find(abs((1-iout).*(uz-uzref))>1e-11);
  ntmp=length(ind);
  disp(['# of points with gradient error greater than 1e-11 = ',num2str(ntmp)])
  dmax=0;
  for i=ind',
      d=min(abs(zg(i)-zfin));
      if d>dmax,
          dmax=d;
      end
  end
  if dmax >0,
    figure(7)
    plot(real(z),imag(z),'b',real(zg(ind)),imag(zg(ind)),'r*',real(zinter),imag(zinter),'g.')
    disp(['the maximum distance from these points to the boundary is ',num2str(dmax)])
  end 
  

  function [u,uz]=fieldcomp(rho1,rho2,z,nz,wzp,awzp,kappa,zinter,rho1fin, ...
	rho2fin,zfin,nzfin,wzpfin,awzpfin,kappafin,zinterfin,zg,dlim1,ngrtot, ...
	iout,npan,npanfin,za,nza,zb,nzb,rho1a,rho2a,rho1b,rho2b,rho1p,rho2p, ...
    zafin,nzafin,zbfin,nzbfin,rho1afin,rho2afin,rho1bfin,rho2bfin, ...
	rho1pfin,rho2pfin,Ng,ni,s,sfin,theta)
  dlim4=0.09;
  dlim6=0.002;  
% *** Initial screening ***
  disp('Screening starts')
% *** 1 => regular evaluation
% *** 2 => some close evaluation
% *** 3 => some close corner-evaluation
  panlen=zeros(npan,1);
  for k=1:npan
    panlen(k)=sum(awzp((k-1)*Ng+1:k*Ng));
  end
  panlenfin=zeros(npanfin,1);
  for k=1:npanfin
    panlenfin(k)=sum(awzpfin((k-1)*Ng+1:k*Ng));
  end
  kvec=find(iout==0)';          % indicies of points inside
  mylist=zeros(ngrtot,1); 
  mylist(kvec)=1;
  for k=kvec
    for kk=1:npan
      myind=(kk-1)*Ng+1:kk*Ng;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim1 
	mylist(k)=mylist(k)+1;  % special evaluation needed
	break
      end
    end
    for kk=[1 npan]
      myind=(kk-1)*Ng+1:kk*Ng;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim1 
	mylist(k)=mylist(k)+1;  % close corner-evaluation needed
	break
      end
    end
    for kk=4:npan-3,
      myind=(kk-1)*Ng+1:kk*Ng;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim4 
	mylist(k)=mylist(k)+2;  % close evaluation needed
      end
    end
    for kk=1:npanfin
      myind=(kk-1)*Ng+1:kk*Ng;
      d=min(abs(zfin(myind)-zg(k)))/panlenfin(kk);
      if d<dlim6
	mylist(k)=8;  % close evaluation needed
      end
    end
  end

  mylist1=find(mylist==1)';
  mylist2=find(mylist==2)';
  mylist3=find(mylist==3)';
  mylist4=find(mylist==4)';
  mylist5=find(mylist==6)';
  mylist6=find(mylist==8)';
  evalpoints=length(mylist1)+length(mylist2)+length(mylist3) ...
	    +length(mylist4)+length(mylist5)+length(mylist6);
  disp(['Number of evaluation points = ',num2str(evalpoints)])

  [zclose,dclose,kclose]=findbdpoint(zg(mylist5),zfin,sfin, ...
      npanfin,panlenfin,theta,dlim4);
  
  [zclose6,dclose6,kclose6]=findbdpoint(zg(mylist6),zfin,sfin, ...
      npanfin,panlenfin,theta,dlim6);
  
  u=zeros(ngrtot,1);
  uz=zeros(ngrtot,1);
%
  disp(['List1 starts, target points = ',num2str(length(mylist1))])
  for k=mylist1
    [u(k),uz(k)]=regueval(zg(k),z,nz,wzp,awzp,kappa,rho1,rho2);
%    [u(k),uz(k)]=regueval2(zg(k),z,nz,wzp,awzp,kappa,rho1,rho2,rho1p,rho2p, ...
%			   npan,za,nza,zb,nzb,rho1a,rho2a,rho1b,rho2b);
%    [uref,uxref,uyref]=testfun(real(zg(k)),imag(zg(k)),2);
%     uzref=uxref+1i*uyref;
%    abs(u(k)-uref)
%    abs(uz(k)-uzref)
%    pause
  end
  disp(['List2 starts, target points = ',num2str(length(mylist2))])
  for k=mylist2
    [u(k),uz(k)]=speceval(zg(k),z,nz,wzp,awzp,kappa,zinter,rho1,rho2, ...
			  dlim1,panlen,npan,0,Ng);
  end
  disp(['List3 starts, target points = ',num2str(length(mylist3))])
  for k=mylist3
    [u(k),uz(k)]=speceval(zg(k),zfin,nzfin,wzpfin,awzpfin,kappafin,zinterfin, ...
			  rho1fin,rho2fin,dlim1,panlenfin,npanfin,0,Ng);
  end
  disp(['List4 starts, target points = ',num2str(length(mylist4))])
  for k=mylist4
%     [u(k),uz(k)]=speceval2(zg(k),z,nz,wzp,awzp,kappa,zinter, ...
% 			   rho1,rho2,dlim1,panlen,npan,0, ...
% 			   za,nza,zb,nzb,rho1a,rho2a, ...
% 			   rho1b,rho2b,rho1p,rho2p,Ng,ni);
      
    [u(k),uz(k)]=speceval2(zg(k),zfin,nzfin,wzpfin,awzpfin,kappafin,zinterfin, ...
			   rho1fin,rho2fin,dlim1,panlenfin,npanfin,0, ...
			   zafin,nzafin,zbfin,nzbfin,rho1afin,rho2afin, ...
			   rho1bfin,rho2bfin,rho1pfin,rho2pfin,Ng,ni);
  end
  disp(['List5 starts, target points = ',num2str(length(mylist5))])
  k5=1;
  for k=mylist5
    [u(k),~]=speceval2(zg(k),zfin,nzfin,wzpfin,awzpfin,kappafin,zinterfin, ...
			   rho1fin,rho2fin,dlim1,panlenfin,npanfin,0, ...
			   zafin,nzafin,zbfin,nzbfin,rho1afin,rho2afin, ...
			   rho1bfin,rho2bfin,rho1pfin,rho2pfin,Ng,ni);
    [~,uz(k)]=closeeval(zg(k),zclose(k5),dclose(k5),z,nz,wzp,awzp, ...
			  kappa,zinter,rho1,rho2, ...
			  dlim1,panlen,npan,0, ...
			  za,nza,zb,nzb,rho1a,rho2a, ...
			  rho1b,rho2b,rho1p,rho2p,Ng,ni,dlim4);
    k5=k5+1;
  end
  disp(['List6 starts, target points = ',num2str(length(mylist6))])
  k6=1;
  for k=mylist6
    [u(k),~]=speceval2(zg(k),zfin,nzfin,wzpfin,awzpfin,kappafin,zinterfin, ...
			   rho1fin,rho2fin,dlim1,panlenfin,npanfin,0, ...
			   zafin,nzafin,zbfin,nzbfin,rho1afin,rho2afin, ...
			   rho1bfin,rho2bfin,rho1pfin,rho2pfin,Ng,ni);
    [~,uz(k)]=closeeval(zg(k),zclose6(k6),dclose6(k6),zfin,nzfin,wzpfin, ...
			  awzpfin,kappafin,zinterfin,rho1fin,rho2fin, ...
			  dlim1,panlenfin,npanfin,0, ...
			  zafin,nzafin,zbfin,nzbfin,rho1afin,rho2afin,...
			  rho1bfin,rho2bfin,rho1pfin,rho2pfin,Ng,ni,dlim6);
    k6=k6+1;
  end
  
  u(iout==1)=mean(u(kvec)); % outside values set to something
%  
%
  function [zc,dc,kc]=findbdpoint(zt,z,s,npan,panlen,theta,dlim4)
% find the closed point zc, the shortest distance relative to the 
% panel length, and the corresponding panel to the given target
% points zt.
% Use Muller's method for root finding.
  nt=length(zt);
  zc=zeros(nt,1);
  dc=zeros(nt,1);
  kc=zeros(nt,1);
  nmax=100;
  myeps=1e-13;
  for k=1:nt,
    for kk=1:npan
      myind=(kk-1)*16+(1:16);
      zs=z(myind);
      [d,id]=min(abs(zs-zt(k)));
      d=d/panlen(kk);
      if d<dlim4,
        stmp=s(myind(id));
        kkmin=kk;
        break
      end
    end
    s1=stmp;
    s2=stmp+0.01;
    s3=stmp-0.01;
    [s0,~,~] = muller(nmax,myeps,theta,zt(k),s1,s2,s3);
    zc(k)=zfunc(s0,theta);
    dc(k)=abs(zt(k)-zc(k))/panlen(kkmin);
    kc(k)=kkmin;
  end    
%
  function [u,uz]=regueval(zt,z,nz,wzp,awzp,kappa,rho1,rho2)
  u=(rho1.'*K1targ(z-zt,nz,wzp,kappa)+rho2.'*K2targ(z-zt,nz,wzp))/pi;
  uz=(rho1.'*K1ztarg(z-zt,nz,wzp,kappa)+rho2.'*K2ztarg(z-zt,nz,wzp))/pi;

  function [u,uz]=regueval2r(zt,z,nz,wzp,awzp,kappa,rho1,rho2,rho1p,rho2p)
  u=(rho1.'*K1rtarg(z-zt,nz,wzp)- rho1p.'*K1ptarg(z-zt,nz,wzp) ...
       +rho2.'*K2targ(z-zt,nz,wzp))/pi;
  tmp=rho1.'*K1zrtarg(z-zt,nz,wzp)-rho1p.'*K1zptarg(z-zt,nz,wzp) ...
     +rho2.'*K2zrtarg(z-zt,nz,wzp,kappa)-rho2p.'*K2zptarg(z-zt,nz,wzp);
  uz=tmp/pi; 
  
  function [u,uz]=regueval2(zt,z,nz,wzp,awzp,kappa,rho1,rho2,rho1p,rho2p, ...
			   npan,za,nza,zb,nzb,rho1a,rho2a,rho1b,rho2b,Ng,ni)

  u= (rho1b*K1p0targ(zb-zt,nzb) -rho1a*K1p0targ(za-zt,nza))/pi;
    
  tmp=rho1b*K1zp0targ(zb-zt,nzb)-rho1a*K1zp0targ(za-zt,nza) ...
     +rho2b*K2zp0targ(zb-zt,nzb)-rho2a*K2zp0targ(za-zt,nza);
  uz=tmp/pi;
  
  for k=1:npan,
    myind=(k-1)*Ng+(1:Ng);
    zs=z(myind);
    nzs=nz(myind);
    wzps=wzp(myind);
    awzps=awzp(myind);
    kappas=kappa(myind);
    rho1s=rho1(myind);
    rho2s=rho2(myind);
    rho1ps=rho1p(myind);
    rho2ps=rho2p(myind);
    
    if k<=ni || k>=npan-ni+1,
      [tmp1,tmp2]=regueval(zt,zs,nzs,wzps,awzps,kappas,rho1s,rho2s);
    else
      [tmp1,tmp2]=regueval2r(zt,zs,nzs,wzps,awzps,kappas, ...
			     rho1s,rho2s,rho1ps,rho2ps);
    end
    u=u+tmp1;
    uz=uz+tmp2;
  end
   
  function [u,uz]=speceval(zt,z,nz,wzp,awzp,kappa,zinter,rho1,rho2,dlim1, ...
			   panlen,npan,io,Ng)
  u=0;
  uz=0;
  for k=1:npan
    myind=(k-1)*Ng+(1:Ng);
    zs=z(myind);
    nzs=nz(myind);
    wzps=wzp(myind);
    awzps=awzp(myind);
    kappas=kappa(myind);
    rho1s=rho1(myind);
    rho2s=rho2(myind);
    d=min(abs(zs-zt))/panlen(k);
    if d>dlim1
      [tmp1,tmp2]=regueval(zt,zs,nzs,wzps,awzps,kappas,rho1s,rho2s);
      u=u+tmp1;
      uz=uz+tmp2;
    else
      [CauC,HypC,SupC]=wCHSinit(zinter(k),zinter(k+1),zt,zs,wzps,io);
      tmp=rho1s.'*K1targClose(CauC,HypC,zs-zt,nzs,wzps,kappas) ...
	 +rho2s.'*K2targClose(CauC,zs-zt,nzs,wzps);
      u=u+tmp/pi;
      tmp=rho1s.'*K1ztargClose(CauC,HypC,SupC,zs-zt,nzs,wzps,kappas) ...
	 +rho2s.'*K2ztargClose(CauC,HypC,zs-zt,nzs,wzps);
      uz=uz+tmp/pi;
    end
  end

  function [u,uz]=closeeval(zt,zclose,dclose,z,nz,wzp,awzp, ...
			  kappa,zinter,rho1,rho2, ...
			  dlim1,panlen,npan,io,za,nza,zb,nzb,rho1a,rho2a,...
			  rho1b,rho2b,rho1p,rho2p,Ng,ni,dlim4)
   if dlim4>0.08,
     n=8;
     x=(cos(pi*(n:-1:0)'/n)+1)/2; % Chebyshev nodes in ascending order
     x=x*dlim4/x(2);
  else
    n=10;
    x=(cos(pi*(n:-1:0)'/n)+1)/2; % Chebyshev nodes in ascending order
    x=x*dclose/x(2)*10;
  end
  zts=zclose+x*(zt-zclose)/dclose;
  
  f=zeros(n+1,1);
  g=zeros(n+1,1);
  % value at the closest boundary point
  [g(1),ux,uy]=testfun(real(zclose),imag(zclose),2);
  f(1)=ux+1i*uy;
  if dlim4>0.08,
    for k=2:n+1,
      [g(k),f(k)]=speceval(zts(k),z,nz,wzp,awzp,kappa,zinter,rho1,rho2,dlim1, ...
			   panlen,npan,io,Ng);
    end
  else
    for k=2:n+1,
      [g(k),f(k)]=speceval2(zts(k),z,nz,wzp,awzp,kappa,zinter,rho1,rho2,dlim1, ...
			    panlen,npan,io,za,nza,zb,nzb,rho1a,rho2a,...
			    rho1b,rho2b,rho1p,rho2p,Ng,ni);
    end
  end
  uz=chebbary(dclose,x,f);
  u=chebbary(dclose,x,g);
  
%  [u,~]=speceval(zt,z,nz,wzp,awzp,kappa,zinter,rho1,rho2,dlim1, ...
% 			   panlen,npan,io,Ng);
  
  function [u,uz]=speceval2(zt,z,nz,wzp,awzp,kappa,zinter,rho1,rho2,dlim1, ...
			   panlen,npan,io,za,nza,zb,nzb,rho1a,rho2a,...
			   rho1b,rho2b,rho1p,rho2p,Ng,ni)
  u= (rho1b*K1p0targ(zb-zt,nzb) -rho1a*K1p0targ(za-zt,nza))/pi;
    
  tmp=rho1b*K1zp0targ(zb-zt,nzb)-rho1a*K1zp0targ(za-zt,nza) ...
     +rho2b*K2zp0targ(zb-zt,nzb)-rho2a*K2zp0targ(za-zt,nza);
  uz=tmp/pi;

  for k=1:npan,
    myind=(k-1)*Ng+(1:Ng);
    zs=z(myind);
    nzs=nz(myind);
    wzps=wzp(myind);
    awzps=awzp(myind);
    kappas=kappa(myind);
    rho1s=rho1(myind);
    rho2s=rho2(myind);
    rho1ps=rho1p(myind);
    rho2ps=rho2p(myind);
    d=min(abs(zs-zt))/panlen(k);
    if d>dlim1,
      if k<=ni || k>=npan-ni+1,
	[tmp1,tmp2]=regueval(zt,zs,nzs,wzps,awzps,kappas,rho1s,rho2s);
      else
	[tmp1,tmp2]=regueval2r(zt,zs,nzs,wzps,awzps,kappas, ...
			       rho1s,rho2s,rho1ps,rho2ps);
      end
      u=u+tmp1;
      uz=uz+tmp2;
    else
      if k<=ni || k>=npan-ni+1,
	[CauC,HypC,SupC]=wCHSinit(zinter(k),zinter(k+1),zt,zs,wzps,io);
	tmp=rho1s.'*K1targClose(CauC,HypC,zs-zt,nzs,wzps,kappas) ...
	    +rho2s.'*K2targClose(CauC,zs-zt,nzs,wzps);
	u=u+tmp/pi;
	tmp=rho1s.'*K1ztargClose(CauC,HypC,SupC,zs-zt,nzs,wzps,kappas) ...
	    +rho2s.'*K2ztargClose(CauC,HypC,zs-zt,nzs,wzps);
	uz=uz+tmp/pi;
      else
	[LogC,CauC,HypC]=wLCHinit(zinter(k),zinter(k+1),zt,zs,nzs,io);
	tmp=0.5*rho1s.'*real(CauC) ...
	    -rho1ps.'*K1ptargClose(CauC,zs-zt,nzs,wzps) ...
	    +rho2s.'*K2targClose2(CauC,zs-zt,nzs,wzps);
	u=u+tmp/pi;

	tmp=0.5*rho1s.'*conj(HypC) ...
	    -rho1ps.'*K1zptargClose(CauC,HypC,zs-zt,nzs,wzps) ...
	    +rho2s.'*K2zrtargClose(LogC,CauC,zs-zt,nzs,kappas) ...
	    -rho2ps.'*K2zptargClose(LogC,CauC,zs-zt,nzs,awzps);
	uz=uz+tmp/pi;
      end
    end
  end  
  
  function K1=K1targ(zm,nz,wzp,kappa)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=real((f1a./zm.^2+0.5./zm).*wzp/1i) ...
    -kappa.*real(conj(nz).*zm).*real(wzp./zm/1i)+0.5*kappa.*abs(wzp);

  function K1=K1targClose(CauC,HypC,zm,nz,wzp,kappa)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=K1targ(zm,nz,wzp,kappa)+real(f1a.*HypC)+0.5*real(CauC) ...
    -kappa.*real(conj(nz).*zm).*real(CauC);
					       
  function K2=K2targ(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);    
  K2=f2.*real(wzp./zm/1i)+0.25*abs(wzp);
  
  function K2=K2targClose(CauC,zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2=K2targ(zm,nz,wzp)+f2.*real(CauC);

  function K2=K2targClose2(CauC,zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2=f2.*real(CauC)+0.25*abs(wzp);
  
  function K1z=K1ztarg(zm,nz,wzp,kappa)
  f1=0.5*real(conj(nz).*zm).*nz;
  f2=-real(conj(nz).*zm);
  K1z=conj(2*f1.*wzp./zm.^3/1i+0.5*wzp./zm.^2/1i) ...
      -0.5*nz.*real(nz.*wzp./zm.^2/1i) ...
      +kappa.*(conj(f2.*wzp./zm.^2/1i)+nz.*real(wzp./zm/1i));
  
  function K1z=K1ztargClose(CauC,HypC,SupC,zm,nz,wzp,kappa)
  f1=0.5*real(conj(nz).*zm).*nz;
  f2=-real(conj(nz).*zm);
  K1z=K1ztarg(zm,nz,wzp,kappa)+conj(2*f1.*SupC+0.5*HypC)-0.5*nz.*real(nz.*HypC) ...
      +kappa.*(conj(f2.*HypC)+nz.*real(CauC));
  
  function K2z=K2ztarg(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2z=conj(f2.*wzp./zm.^2/1i)+0.5*nz.*real(wzp./zm/1i);
  
  function K2z=K2ztargClose(CauC,HypC,zm,nz,wzp)  
  f2=-0.5*real(conj(nz).*zm);
  K2z=K2ztarg(zm,nz,wzp)+conj(f2.*HypC)+0.5*nz.*real(CauC);

  function K2z=K2ztargClose2(CauC,HypC,zm,nz,wzp)  
  f2=-0.5*real(conj(nz).*zm);
  K2z=conj(f2.*HypC)+0.5*nz.*real(CauC);

  function K1p=K1p0targ(zm,nz)
  rtau=imag(conj(nz).*zm);
  K1p=0.5*rtau.*real(nz./zm);
%
  function K1p=K1ptarg(zm,nz,wzp)
  rtau=imag(conj(nz).*zm);
  K1p=0.5*rtau.*real(wzp./zm/1i);

  function K1p=K1ptargClose(CauC,zm,nz,wzp)
  rtau=imag(conj(nz).*zm);
  K1p=0.5*rtau.*real(CauC);

  function K1zp=K1zp0targ(zm,nz)
  rtau=imag(conj(nz).*zm);
  K1zp=0.5*(-1i*nz.*real(nz./zm)+rtau.*conj(nz./zm.^2));

  function K1zp=K1zptarg(zm,nz,wzp)
  rtau=imag(conj(nz).*zm);
  K1zp=0.5*(-1i*nz.*real(wzp./zm/1i)+rtau.*conj(wzp./zm.^2/1i));

  function K1zp=K1zptargClose(CauC,HypC,zm,nz,wzp)
  rtau=imag(conj(nz).*zm);
  K1zp=0.5*(-1i*nz.*real(CauC)+rtau.*conj(HypC));

  function K1r=K1rtarg(zm,nz,wzp)
  K1r=0.5*real(wzp./zm/1i);

  function K1r=K1rtargClose(CauC,zm,nz,wzp)
  K1r=0.5*real(CauC);
    
  function K1zr=K1zrtarg(zm,nz,wzp)
  K1zr=0.5*conj(wzp./zm.^2/1i);

  function K1zr=K1zrtargClose(HypC,zm,nz,wzp)
  K1zr=0.5*conj(HypC);

  function K2zr=K2zrtarg(zm,nz,wzp,kappa)
  K2zr=0.5./conj(nz).*conj(wzp./zm/1i) ...
       -0.5*kappa.*log(abs(zm)).*wzp/1i ...
       -0.5*kappa.*zm.*real(wzp./zm/1i);

  function K2zr=K2zrtargClose(LogC,CauC,zm,nz,kappa)
  K2zr=0.5./conj(nz).*conj(CauC) ...
       -0.5*kappa.*LogC.*nz-0.5*kappa.*zm.*real(CauC);

  function K2zp=K2zp0targ(zm,nz)
  rtau=imag(conj(nz).*zm);
  K2zp=-0.5i*log(abs(zm)).*nz ...
       -0.5*rtau./conj(nz).*conj(nz./zm);

  function K2zp=K2zptarg(zm,nz,wzp)
  rtau=imag(conj(nz).*zm);
  K2zp=-0.5*log(abs(zm)).*wzp ...
       -0.5*rtau./conj(nz).*conj(wzp./zm/1i);

  function K2zp=K2zptargClose(LogC,CauC,zm,nz,awzp)
  K2zp=-0.5i*LogC.*nz-0.25*(1i*nz.*awzp+zm.*conj(1i*CauC));
  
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

  function errplot(u,uref,uz,uzref,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=abs(uref((k-1)*ngr+(1:ngr))-u((k-1)*ngr+(1:ngr)));
  end
  F1=log10(F1);
  maxa_err=max(max(F1));
  disp(['max field error = ',num2str(max(max(F1)))])
  figure(4)
  imagesc(xg,yg,F1,[log10(eps) maxa_err]);      
  colormap(flipud(pink(256)))
  axis xy
  colorbar
  title('${\rm Log}_{10}$ of absolute error in $u({\bf x})$', ...
	'Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
%
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=abs(uzref((k-1)*ngr+(1:ngr))-uz((k-1)*ngr+(1:ngr)));
  end
  F1=log10(F1);
  maxa_err=max(max(F1));
  disp(['max gradient field error = ',num2str(max(max(F1)))])
  figure(5)
  imagesc(xg,yg,F1,[log10(eps) maxa_err]);      
  colormap(flipud(pink(256)))
  axis xy
  colorbar
  title('${\rm Log}_{10}$ of absolute error in $|\nabla u({\bf x})|$', ...
	'Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  
  function iout=Ineval(zg,theta,np)
  iout=zeros(np,1);            % point assumed to be inside
  thetag=abs(angle(zg));
  iout(thetag>theta/2)=1;     % point is outside
  sg=0.5+thetag/theta;
  iout(abs(zg)>sin(pi*sg))=1; % point is outside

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
    Ng=length(T);
  Rstor=zeros(8*Ng,8*Ng,nse);
  Kstor=zeros(12*Ng,12*Ng,nse);
  myind1=[1:3*Ng 6*Ng+1:9*Ng];
  myind2=[3*Ng+1:6*Ng 9*Ng+1:12*Ng];
  for level=1:nsub
    [z,nz,wzp,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref);  
    MK=MKmatinit(z,nz,wzp,kappa,awzp,6*Ng);
    MK(myind1,myind1)=0;
    MK(myind2,myind2)=0;
    MAT=eye(12*Ng)+MK;
    if level==1                     %  Initializer for R
      R=eye(8*Ng);
    end
    if level >= prema
      Kstor(:,:,level-prema+1)=MK;
      Rstor(:,:,level-prema+1)=R;
    end
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  
  function A=SchurBana(P,PW,K,A,starL,circL)
  Ng=length(P)/8;
  starS=[Ng+1:3*Ng 5*Ng+1:7*Ng];
  circS=[1:Ng 3*Ng+1:5*Ng 7*Ng+1:8*Ng];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=myinv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)=PTA*P+PTAU*DVAUIVAP;
  A(circS,circS)=DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;

  function b=SchurBanaLs(K,A,starL,circL,rhs)
  VA=K(circL,starL)*A;
  AU=A*K(starL,circL);
  DVAU=K(circL,circL)-VA*K(starL,circL);
  b=zeros(length(rhs),1);
  DVAUIrhs=mylins(DVAU,rhs(circL));
  DVAUIVArhs=mylins(DVAU,VA*rhs(starL));
  b(starL)=A*rhs(starL)+AU*DVAUIVArhs-AU*DVAUIrhs;
  b(circL)=DVAUIrhs-DVAUIVArhs;

  function x=mylins(M,b)
% *** equation (9) in Henderson & Searle ***
  np=length(M)/2;
  b1=b(1:np);
  b2=b(np+1:2*np);
  A=M(1:np,1:np);
  U=M(1:np,np+1:2*np);
  V=M(np+1:2*np,1:np);
  D=M(np+1:2*np,np+1:2*np);  
  x=[ (A-U/D*V)\b1-A\(U*((D-V/A*U)\b2));
     -D\(V*((A-U/D*V)\b1))+(D-V/A*U)\b2];

  function Mi=myinv(M)
% *** equation (9) in Henderson & Searle ***
  np=length(M)/2;
  A=M(1:np,1:np);
  U=M(1:np,np+1:2*np);
  V=M(np+1:2*np,1:np);
  D=M(np+1:2*np,np+1:2*np);  
  Mi=[inv(A-U/D*V) -A\U/(D-V/A*U);
      -D\V/(A-U/D*V) inv(D-V/A*U)];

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

  function MK=MKmatinit(z,nz,wzp,kappa,awzp,N)
% *** 4 kernels for 2x2 integral equation system ***
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  for m=1:N
    zm=z(m)-z;
    zm0=conj(zm)./zm;
    K11(:,m)= 0.25*imag((3+nz(m)^2*zm0)*wzp(m)./zm) ...
	     -0.5*kappa(m)*imag(nz(m)*wzp(m)*zm0);	      
    K12(:,m)=-0.25*imag(nz(m)*wzp(m)*zm0);
    K21(:,m)= 0.25*imag((3*nz-nz(m)^2*(conj(nz)-2*nz.*zm0))*wzp(m)./zm.^2) ...
	     +0.5*kappa(m)*imag(nz(m)*(conj(nz)-nz.*zm0)*wzp(m)./zm);
    K22(:,m)= 0.25*imag(nz(m)*(conj(nz)-nz.*zm0)*wzp(m)./zm);
  end
% *** correct diagonal terms ***
  K11(1:N+1:end)=0.5*kappa.*awzp;
  K12(1:N+1:end)=0.25*awzp;
  K21(1:N+1:end)=0.25*kappa.^2.*awzp;
  K22(1:N+1:end)=0.5*kappa.*awzp;
  MK=2/pi*[K11 K12; K21 K22]; % assemble the matrix blocks
  
  function [z,zp,nz,wzp,kappa,awzp,zinter,np,s]=zinit(theta,sinter, ...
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
  awzp=w.*abs(zp);
  kappa = imag(zpp./zp)./abs(zp);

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
  Ng=length(T);
  A=ones(Ng);
  AA=ones(2*Ng,Ng);
  T2=[T-1;T+1]/2;
  W2=[W;W]/2;
  for k=2:Ng
    A(:,k)=A(:,k-1).*T;
    AA(:,k)=AA(:,k-1).*T2;   
  end
  IP=AA/A;
  IPW=IP.*(W2*(1./W)');

  function Pbc=Pbcinit(IP)
  Pbc=blkdiag(IP,rot90(IP,2));

  function Pbc=Poper(IP)
  Ng=length(IP)/2;
  Pbc=blkdiag(eye(Ng),IP,rot90(IP,2),eye(Ng));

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
%
  function [wcmpL,wcmpC,wcmpH]=wLCHinit(a,b,ztg,zsc,nz,io)
% *** zt is target vector in transformed plane ***
  Ng=length(zsc);
  cc=(b-a)/2;
  zt=(ztg-(b+a)/2)/cc;
  zsctr=(zsc-(b+a)/2)/cc;

  c1=(1-(-1).^(1:Ng))./(1:Ng);
  c2=-(1/(1-zt)+(-1).^(0:Ng-1)/(1+zt));
  
  upp=log(1-zt);
  loo=log(-1-zt);
  if io==1 % point is outside
    if imag(zt)>0 && abs(real(zt))<1
      loo=loo+2i*pi;
    end
  else     % point is inside
    if imag(zt)<0 && abs(real(zt))<1
      loo=loo-2i*pi;    
    end
  end

  f=zeros(Ng+1,1); % f(k+1)=\int_{-1}^1 p_k(z)/(z-zt) dz 
  fp=zeros(Ng,1);  % fp(k+1)=\int_{-1}^1 p'_k(z)/(z-zt) dz 
  q=zeros(Ng,1);   % q(k+1)=\int_{-1}^1 p_k(z)*log(z-zt) dz 

  f(1)=upp-loo;
  f(2)=2+zt*f(1);
  fp(2)=f(1);

  for k=1:Ng-1,
    f(k+2)  =( (2*k+1)*zt*f(k+1)-k*f(k) )/(k+1);
  end

  q(1)=2*upp-(zt+1)*f(1)-2+2*log(cc);
  for k=1:Ng-1,
    q(k+1)=(f(k)-f(k+2))/(2*k+1);
  end

  for k=1:Ng-2,
    fp(k+2) =(2*k+1)*f(k+1)+fp(k);
  end
% Now add corrections so that fp(k+1)=\int_{-1}^1 p_k(z)/(z-zt)^2 dz
% with p_k the Legendre polynomial of degree k.
  fp=fp+c2.'; 

  U=legepols(zsctr,Ng-1);
%  U=inv(U.');
  U=U.';
%  wcmpL=imag(U*q*cc.*conj(nz));
%  wcmpC=U*f(1:Ng)/1i;
%  wcmpH=U*fp/1i/cc;
  wcmpL=imag(U\q*cc.*conj(nz));
  wcmpC=U\f(1:Ng)/1i;
  wcmpH=U\fp/1i/cc;
%
%
%  
  function p = legepols(x,n)
  % return values of legendre polynomial p_0(x), p_1(x), ..., p_n(x)
  m=length(x);
  p=ones(m,n+1);

  if n == 0 
    return
  end
  p(:,2)=x;
  for k=1:n-1
    p(:,k+2)=( (2*k+1)*x.*p(:,k+1) - k*p(:,k) )/(k+1);
  end
%  
%
%
  function [z,niter,err] = muller(nmax,eps,theta,zt,z1,z2,z3)
% Muller's method for root finding
% taylored for finding a point on the curve whose normal vector
% passes through the target point zt.
%
% nmax - maximum number of iterations
% eps - desired precision
% theta - the angle parameter for the curve
% zt - the target point
% z1,z2,z3 - three initial guesses for the root
%
% initialize variables
  niter = 0;                      % counts iteration steps
  err=100*eps;                    % percent error
  if nargin == 4
    x = rand(1,3);   % 3 initial guesses
    z1 = x(1); z2 = x(2); z3 = x(3);
  end

  w1 = mullerfunc(z1,theta,zt);
  w2 = mullerfunc(z2,theta,zt);
  w3 = mullerfunc(z3,theta,zt);

% iterate until max iterations or tolerance is met
%while niter < nmax && (err>eps || abs(w3)>1e-30),
  while niter < nmax && err>eps,    
    niter = niter + 1  ;        % update iteration step
    
    h1=z2-z1;
    h2=z3-z2;
    lambda=h2/h1;
    g=w1*lambda*lambda-w2*(1+lambda)*(1+lambda)+w3*(1+2*lambda);
    det=g*g-4*w3*(1+lambda)*lambda*(w1*lambda-w2*(1+lambda)+w3);
    
    h1=g+sqrt(det);
    h2=g-sqrt(det);
    %    
    if (abs(h1)>abs(h2))
        lambda=-2*w3*(1+lambda)/h1;
    else
        lambda=-2*w3*(1+lambda)/h2;
    end
    
    z1=z2;
    w1 = w2;
    z2=z3;
    w2 = w3;
    z3 = z2+lambda*(z2-z1);
    w3 = mullerfunc(z3,theta,zt);

    err=abs((z3-z2)/z3);    
  end
  z=z3;
%
%
%
  function f = mullerfunc(x,theta,zt)
% return the value of the Legendre expansion of order n at x,
% the expansion coefficients are given by coef.
  z=zfunc(x,theta);
  zp=zpfunc(x,theta);
  zn=-1i*zp./abs(zp);
  f=imag((zt-z)*conj(zn));
%
%
%
  function ff=chebbary(xx,x,f)
% barycentric interpolation using Chebyshev nodes of the second kind,
% the nodes x could be scaled and shifted. 
% Nodes are in the ascending order!
%
% From Jean-Paul Berrut and Lloyd N. Trefethen
% "Barycentric Lagrange Interpolation" SIAM Review, Vol. 46, No. 3, 
% pp. 501–517, 2004.
%
  n=length(x)-1;
% c contains Chebyshev interpolation weights. It
% remain the same if nodes are shifted and/or scaled
% due to cancellation of common factors.
%
% It can be computed in O(n) operations.
% Equispaced nodes is the only other case where 
% the weights can be computed in O(n) time.
  c=[1/2; ones(n-1,1); 1/2].*(-1).^((n:-1:0)'); 
  numer = zeros(size(xx));
  denom = zeros(size(xx));
  exact = zeros(size(xx));
  for j = 1:n+1
    xdiff = xx-x(j);
    temp = c(j)./xdiff;
    numer = numer + temp*f(j);
    denom = denom + temp;
    exact(xdiff==0) = 1;
  end
  ff = numer./denom;
  jj = find(exact); ff(jj) = f(exact(jj));
%
%
  function d=legediff(n)
% returns a matrix d which maps the legendre expansion with coefficients c
% to the Legendre expansion coefficients of its derivative. 
    d=zeros(n);
    for k=2:2:n,
      d(1:2:k-1,k)=2*((1:2:k-1)'-1)+1;
    end
    for k=3:2:n,
      d(2:2:k-1,k)=2*((2:2:k-1)'-1)+1;
    end
