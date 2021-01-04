  function regular9e
% **************************************************
% *** seemingly better stability in reconstruction *
% *** Dirichlet problem of the biharmonic          * 
% *** equation on a curve with corners             *
% *** refined coarse mesh and field evaluation     *
%
% changed by Shidong Jiang on 08/17/2017
%
% Observation: the cancellation error is largest when 
% the target point is either close to the corner or the end
% point of the panels.
%
% Changes: put the speceval in 9b into 9d
%
% 
%
% **************************************************
  close all
  format short E
  format compact
% *** Comments on the parameters ************************************
%
% iref: Coarse mesh refinement towards corner vertex. This parameter
%      should be chosen as the smallest integer which makes "list3"
%      empty. Do not set "iref" larger than necessary. Ideally, we
%      want to get rid of "iref".
%
% prema: This parameter determines the degree to which "rho" is
%      reconstructed on the fine grid. If one wants to study
%      asymptotics of rho, then set 
%        "prema=2". 
%      The original purpose of "prema" is savings when working with 
%      "list3", in which case "prema" should be set to
%        "prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub)".
%  
% *** User specified quantities *************************************
  ifun=2;          % Shidong's case number
  theta=1.5*pi/2;      % corner opening angle: 0.67*pi/2<=theta<=1.6*pi/2
  t=theta*2/pi;
  if t>=1.7 
    npan0=30;
    iref=10;
  elseif t>=1.2 
    npan0=26;
    iref=8;
  elseif t<=0.5
    npan0=28;
    iref=8;
  elseif t<=0.6
    npan0=24;
    iref=8;
  elseif t<=0.8
    npan0=20;
    iref=8;
  elseif t<=0.96
    npan0=22;
    iref=8;
  else
    npan0=24;
    iref=6;
  end
  %npan0=26;        % number of un-refined coarse panels
  %iref=8;          % see explanation above
  nsubini=nsubinit(theta); % number of RCIP subdivisions
  if t>=1.7
    nsubini=nsubini+14;
  elseif t>=1.6
    nsubini=nsubini-1;
  elseif t>=1.5
    nsubini=nsubini-4;
%   elseif t>=1.2
%     nsubini=nsubini-3;
  elseif t>=1.1
    nsubini=nsubini-2;
  elseif t<=0.96
    nsubini=nsubini-4;
  end
  
  nsub=nsubini
  nmax=0;
  if t==1.0
    nsub=22;
    nmax=44;
  elseif t==1.1
    nsub=24;
    nmax=34;
  elseif t==1.2
    nsub=25;
    nmax=22;
  elseif t==1.3
    nsub=31;
    nmax=11;
  elseif t==1.4
    nsub=39;
    nmax=14;
  elseif t==1.5
    nsub=42;
    nmax=19;
  elseif t==1.6
    nsub=52;
    nmax=17;
  end
  
  prema=2;         % see explanation above
  dlim1=1;         % closeness parameter for 16-point quadrature
  ngr=300;         % field evaluation at ngr^2 points
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain
  
% ****************************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  Pbc2=blkdiag(Pbc,Pbc);
  PWbc2=blkdiag(PWbc,PWbc);
%
% *** Panels, points, and weights ***
  % break the mid 2*k1 panels into k2 panels
  if t>=1.6
    k1=2;
    k2=5;
  elseif t>=1.5
    k1=4;
    k2=9;
  elseif t>=1.3
    k1=3;
    k2=7;
  elseif t>=1.1
    k1=2;
    k2=5;
  elseif t<=0.5
    k1=5;
    k2=15;
  elseif t<=0.6
    k1=5;
    k2=13;
  elseif t<=0.7
    k1=5;
    k2=15;
  elseif t<=0.9
    k1=5;
    k2=13;
  elseif t<=0.96
    k1=4;
    k2=11;
  else
    k1=1;
    k2=3;
  end

  [sinter,sinterdiff,npan]=panelinit(iref,npan0,k1,k2);
  [z,zp,nz,wzp,kappa,awzp,zinter,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
  ntot=2*np;
  [xg,yg,zg,ngrtot]=targinit(xylim,ngr);
%
% *** The M_coa^{\circ} and K_coa^{\circ} matrices are set up ***
  Mcirc=MKmatinit(z,nz,kappa,awzp,np);
  starind=[np-31:np 1:32 2*np-31:2*np np+1:np+32];
  Mcirc(starind,starind)=zeros(128);
%
% *** Construct the right hand side ***
  [g,gx,gy]=testfun(real(z),imag(z),ifun);
  gn=(gx.*imag(zp)-gy.*real(zp))./abs(zp);
  rhs=2*[g;gn];  
%  
% *** Recursion for the R matrix ***
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
% iterate to find the optimal nsub which achieves minimal residual  
%   rerrmin=1;
%   %for nsub=nsubini+(-10:5),
%   for nmax=0:25,
%   
%   %prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub);
%   nse=nsub-prema+1;
%   [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc2,PWbc2,nsub,...
% 			prema,nse,npan0,iref,starL,circL,nmax);
%   RG=speye(ntot);
%   RG(starind,starind)=R;  
% %
% % *** Solving main linear system ***
%   [rhotilde,iter,trueres]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
%   if rerrmin>trueres,
%       rerrmin = trueres
%       nmaxmin = nmax
%   end
%   disp(['GMRES iter RCIP = ',num2str(iter)])
%   end
% %  k=k+1;
% %  end
%   rerrmin
%   nmaxmin
%   pause
% rerun with the optimal nsub to compute the solution  
  %nsub=nsubmin;
  %nmax=nmaxmin;
  disp(['nsub = ', num2str(nsub), '; nmax = ', num2str(nmax)])
%  prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub);
  nse=nsub-prema+1;
  
  
  % try to find asymptotic pattern in R or MAT
  if 1==2,
  level=1;
  Rt=zeros(128,128,50);
  Mt=zeros(192,192,50);
  k=1;
  for nsubh=10:30
    [z,nz,kappa,awzp]=zlocinit(theta,T,W,nsubh,level,npan0,iref);  
    MK=MKmatinit2(z,nz,kappa,awzp,96,nsubh,level,npan0,iref);
    MAT=eye(192)+MK;
    
    R=myinv(MAT(starL,starL));

	R=SchurBana(Pbc2,PWbc2,MAT,R,starL,circL);
    Mt(:,:,k)=MAT;
    Rt(:,:,k)=R;
    k=k+1;

  end
  
  
  % Mscale is the limit of MAT(:,:,nsub)./MAT(:,:,nsub+1) with level=1
  M11=[2*ones(48) ones(48); ones(48) 2*ones(48)];
  M11(1:97:end)=1;
  M12=2*ones(96);
  M21=[2*ones(48) 0.5*ones(48); 0.5*ones(48) 2*ones(48)];
  M22=M11;
  Mscale=[M11 M12; M21 M22];

  
  % Rscale is the limit of R(:,:,nsub)./R(:,:,nsub+1) with level=1
  Rscale=[ones(64) 2*ones(64);0.5*ones(64) ones(64)];
  
  for i=1:k-2
      i
      ratio=Mt(1:96,1:96,i)./Mt(1:96,1:96,i+1);      
      [I,J]=find(round(ratio)-M11~=0);
      length(I)
  
      ratio=Mt(1:96,97:192,i)./Mt(1:96,97:192,i+1);      
      norm(round(ratio)-M12)          
      
      ratio=Mt(97:192,97:192,i)./Mt(97:192,97:192,i+1);
      norm(round(ratio)-M22)
      
      ratio=Mt(97:192,1:96,i)./Mt(97:192,1:96,i+1); 
      norm(round(2*ratio)-2*M21)
      
      pause
       ratio=2*Rt(:,:,i)./Rt(:,:,i+1);
       ratio=round(ratio);
       norm(ratio-2*Rscale)/norm(ratio)
       pause
 
  end
  pause
  end
  
  
  
  
  [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc2,PWbc2,nsub,prema,nse,npan0, ...
			iref,starL,circL,nmax);
  RG=speye(ntot);
  RG(starind,starind)=R;  
%
% *** Solving main linear system ***
  [rhotilde,iter]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
  disp(['GMRES iter RCIP = ',num2str(iter)])
%
% *** Construction of fine grid ***
  [sinterfin,sinterdifffin,npanfin]=panelinit(nse+iref,npan0,k1,k2);  
  [zfin,~,nzfin,wzpfin,kappafin,awzpfin,zinterfin,npfin,sfin]= ...
      zinit(theta,sinterfin,sinterdifffin,T,W,npanfin);
%
% *** Reconstruction of layer density on the fine grid ***
  rhot=rhotilde(starind);
  pts2=16*(nse+2);
  rhofinloc=zeros(4*pts2,1);
  PbcL=Poper(IP);
  Pbc2L=blkdiag(PbcL,PbcL);
  for k=nse:-1:1
    Kcirc=Kstor(:,:,k);
    Kcirc(starL,starL)=zeros(128);
    MAT=eye(192)+Kcirc;
    MAT(starL,starL)=myinv(Rstor(:,:,k));
    tmp=Pbc2L*rhot;
    rhot=tmp-Kcirc*mylins(MAT,tmp);
    myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
    rhofinloc([myindL 2*pts2+myindL])=rhot(circL);
    rhot=rhot(starL);
  end
  myindL=nse*16+1:(4+nse)*16;
  rhofinloc([myindL 2*pts2+myindL])=Rstor(:,:,1)*rhot;
%  clear Kstor Rstor
  rhofin=zeros(2*npfin,1);
  rhofin(1:pts2)=rhofinloc(pts2+1:2*pts2);
  rhofin(pts2+(1:np-64))=rhotilde(33:np-32);
  rhofin(npfin-pts2+1:npfin)=rhofinloc(1:pts2);
  rhofin(npfin+1:npfin+pts2)=rhofinloc(3*pts2+1:4*pts2);
  rhofin(npfin+pts2+(1:np-64))=rhotilde(np+33:2*np-32);
  rhofin(2*npfin-pts2+1:2*npfin)=rhofinloc(2*pts2+1:3*pts2);
  rhoxfin=rhofin(1:npfin);
  rhoyfin=rhofin(npfin+1:2*npfin);
%
% *** Zoom of layer densities close to corner ***
  figure(1)
% *** note that points 1:32 must be omitted. They are not rho, but rhohat
  myind=33:npfin/2;
  loglog(sfin(myind),abs(rhoxfin(myind)),'b.', ...
	 sfin(myind),abs(rhoyfin(myind)),'r.')
  title('Reconstruction of $\rho$ to the right of the corner', ...
	'Interpreter','LaTeX')
  grid on
  xlabel('distance to corner','Interpreter','LaTeX')
%  axis([1e-5 1 1e-2 1e3])
  hl=legend('$|\rho_x|$','$|\rho_y|$','Location','NorthEast');
  set(hl,'Interpreter','LaTeX','FontSize',12)
  drawnow
%
  rhohat=RG*rhotilde;
  rhox=rhohat(1:np);
% *** re-definition of rho_y ***
  rhoy=rhohat(np+1:2*np)+2*kappa.*rhohat(1:np);
  rhoyfin=rhoyfin+2*kappafin.*rhoxfin;
%
  [uref,uxref,uyref]=testfun(real(zg),imag(zg),ifun); % reference solution
  uzref=uxref+1i*uyref;
  iout=Ineval(zg,theta,ngrtot);
  [u,uz]=fieldcomp(rhox,rhoy,z,nz,wzp,awzp,zinter,rhoxfin,rhoyfin,zfin, ...
	nzfin,wzpfin,awzpfin,zinterfin,zg,dlim1,ngrtot,iout,npan,npanfin);
%  fieldplot(u,uz,z,xg,yg,xylim,ngr)    
  errplot((1-iout).*u,(1-iout).*uref,(1-iout).*uz,(1-iout).*uzref, ...
	  xg,yg,xylim,ngr)
%
%
% find the maximum distance from points with large errors to the boundary
  ind=find(abs((1-iout).*(uz-uzref))>1e-10);
  ntmp=length(ind);
  disp(['# of points with error greater than 1e-10 = ',num2str(ntmp)])
  dmax=0;
  for i=ind',
      d=min(abs(zg(i)-z));
      if d>dmax,
          dmax=d;
      end
  end
  if dmax >0,
    figure(6)
    plot(real(z),imag(z),'b',real(zg(ind)),imag(zg(ind)),'r*',real(zinter),imag(zinter),'g.')
    disp(['the maximum distance from these points to the boundary is ',num2str(dmax)])
  end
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
  
  function [u,uz]=fieldcomp(rhox,rhoy,z,nz,wzp,awzp,zinter,rhoxfin, ...
	rhoyfin,zfin,nzfin,wzpfin,awzpfin,zinterfin,zg,dlim1,ngrtot, ...
	iout,npan,npanfin)
% *** Initial screening ***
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
  kvec=find(iout==0)';          % indicies of points inside
  mylist=zeros(ngrtot,1); 
  mylist(kvec)=1;
  for k=kvec
    for kk=1:npan
      myind=(kk-1)*16+1:kk*16;
      d=min(abs(z(myind)-zg(k)))/panlen(kk);
      if d<dlim1 
	mylist(k)=mylist(k)+1;  % special evaluation needed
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
  evalpoints=length(mylist1)+length(mylist2)+length(mylist3);
  disp(['Number of evaluation points = ',num2str(evalpoints)])
  u=zeros(ngrtot,1);
  uz=zeros(ngrtot,1);
%
  disp(['List1 starts, target points = ',num2str(length(mylist1))])
  for k=mylist1
    [u(k),uz(k)]=regueval(zg(k),z,nz,wzp,awzp,rhox,rhoy);
  end
  disp(['List2 starts, target points = ',num2str(length(mylist2))])
  for k=mylist2
      [u(k),uz(k)]=speceval(zg(k),z,nz,wzp,awzp,zinter,rhox,rhoy, ...
			  dlim1,panlen,npan,0);
  end
  disp(['List3 starts, target points = ',num2str(length(mylist3))])
  for k=mylist3
    [u(k),uz(k)]=speceval(zg(k),zfin,nzfin,wzpfin,awzpfin,zinterfin, ...
			  rhoxfin,rhoyfin,dlim1,panlenfin,npanfin,0);
  end
  u(iout==1)=mean(u(kvec)); % outside values set to something
  
  function [u,uz]=regueval(zt,z,nz,wzp,awzp,rhox,rhoy)
  u=rhox.'*K1targ(z-zt,nz,wzp)+rhoy.'*K2targ(z-zt,nz,wzp);
  u=(u+rhoy.'*awzp*0.25)/pi;
  uz=(rhox.'*K1ztarg(z-zt,nz,wzp)+rhoy.'*K2ztarg(z-zt,nz,wzp))/pi;
  
  function [u,uz]=speceval(zt,z,nz,wzp,awzp,zinter,rhox,rhoy,dlim1, ...
			   panlen,npan,io)
  u=0;
  uz=0;
  kbad=[];
  for k=1:npan
    myind=(k-1)*16+(1:16);
    zs=z(myind);
    nzs=nz(myind);
    wzps=wzp(myind);
    awzps=awzp(myind);
    rhoxs=rhox(myind);
    rhoys=rhoy(myind);
    d=min(abs(zs-zt))/panlen(k);
    if d>dlim1
      [tmp1,tmp2]=regueval(zt,zs,nzs,wzps,awzps,rhoxs,rhoys);
      u=u+tmp1;
      uz=uz+tmp2;
    else
      if d<0.02,
        kbad=[kbad k];
      else
       %[CauC,HypC,SupC]=wCHSinit(zinter(k),zinter(k+1),zt,zs,wzps,io);
      [~,CauC,HypC,SupC]=wLCHSinit(zinter(k),zinter(k+1),zt,zs,nzs,wzps,awzps,io);
      
      tmp=rhoxs.'*K1targClose(CauC,HypC,zs-zt,nzs,wzps) ...
    	 +rhoys.'*K2targClose(CauC,zs-zt,nzs,wzps);
      u=u+(tmp+rhoys.'*awzps*0.25)/pi;
      
      tmp=rhoxs.'*K1ztargClose(HypC,SupC,zs-zt,nzs,wzps) ...
	     +rhoys.'*K2ztargClose(CauC,HypC,zs-zt,nzs,wzps);
      uz=uz+tmp/pi;
      end
    end
  end
  
  if length(kbad)==2, 
    %kbad
    assert(kbad(2)-kbad(1)==1);
    k1=kbad(1);
    k2=kbad(2);
    myind=(k1-1)*16+(1:32);
    
    zs=z(myind);
    nzs=nz(myind);
    wzps=wzp(myind);
    awzps=awzp(myind);
   
    rhoxs=rhox(myind);
    rhoys=rhoy(myind);      
    
    [~,CauC,HypC,SupC]=wLCHSinit(zinter(k1),zinter(k2+1),zt,zs,nzs,wzps,awzps,io);
    
    tmp=rhoxs.'*K1targClose(CauC,HypC,zs-zt,nzs,wzps) ...
	   +rhoys.'*K2targClose(CauC,zs-zt,nzs,wzps);
    u=u+(tmp+rhoys.'*awzps*0.25)/pi;
    
    tmp=rhoxs.'*K1ztargClose(HypC,SupC,zs-zt,nzs,wzps) ...
	   +rhoys.'*K2ztargClose(CauC,HypC,zs-zt,nzs,wzps);
    uz=uz+tmp/pi;
  else
    for k=kbad,
      myind=(k-1)*16+(1:16);
      zs=z(myind);
      nzs=nz(myind);
      wzps=wzp(myind);
      awzps=awzp(myind);
      rhoxs=rhox(myind);
      rhoys=rhoy(myind);      
      
      [~,CauC,HypC,SupC]=wLCHSinit(zinter(k),zinter(k+1),zt,zs,nzs,wzps,awzps,io);
      tmp=rhoxs.'*K1targClose(CauC,HypC,zs-zt,nzs,wzps) ...
	     +rhoys.'*K2targClose(CauC,zs-zt,nzs,wzps);
      u=u+(tmp+rhoys.'*awzps*0.25)/pi;
      
      tmp=rhoxs.'*K1ztargClose(HypC,SupC,zs-zt,nzs,wzps) ...
	     +rhoys.'*K2ztargClose(CauC,HypC,zs-zt,nzs,wzps);
      uz=uz+tmp/pi;
    end
  end
    
  function K1=K1targ(zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=real((f1a./zm.^2+0.5./zm).*wzp/1i);

  function K1=K1targClose(CauC,HypC,zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  %K1=K1targ(zm,nz,wzp)+0.5*real(CauC)+real(f1a.*HypC);
  K1=real(0.5./zm.*wzp/1i)+0.5*real(CauC)+real(f1a.*HypC);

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
  %K1z=K1ztarg(zm,nz,wzp)+conj(2*f1.*SupC+0.5*HypC)-0.5*nz.*real(nz.*HypC);
  K1z=0.5*conj(HypC)-0.5*nz.*real(nz.*HypC)+conj(2*f1.*SupC);
  
  function K2z=K2ztarg(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2z=conj(f2.*wzp./zm.^2/1i)+0.5*nz.*real(wzp./zm/1i);
  
  function K2z=K2ztargClose(CauC,HypC,zm,nz,wzp)  
  f2=-0.5*real(conj(nz).*zm);
  %K2z=K2ztarg(zm,nz,wzp)+conj(f2.*HypC)+0.5*nz.*real(CauC);
  K2z=0.5*nz.*real(wzp./zm/1i)+0.5*nz.*real(CauC)+conj(f2.*HypC);
    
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
  iout(thetag>=theta/2)=1;     % point is outside
  sg=0.5+thetag/theta;
  iout(abs(zg)>=sin(pi*sg))=1; % point is outside

  function [xg,yg,zg,ngrtot]=targinit(xylim,ngr)
  xg=linspace(xylim(1),xylim(2),ngr);
  yg=linspace(xylim(3),xylim(4),ngr);
  ngrtot=ngr^2;
  zg=zeros(ngrtot,1);
  for k=1:ngr
    zg((k-1)*ngr+(1:ngr))=xg(k)+1i*yg;
  end
  
  function [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc,PWbc,nsub,prema,nse, ...
				 npan0,iref,starL,circL,nmax)
  Rstor=zeros(128,128,nse);
  Kstor=zeros(192,192,nse);
  
  if 1==1
% Mscale is the limit of MAT(:,:,nsub)./MAT(:,:,nsub+1) with level=1      
    A=ones(48);
    
    M11=[2*A A; A 2*A];
    M22=M11;
    M12=2*ones(96);
    M21=[2*A 0.5*A; 0.5*A 2*A];    
    Mscale=[M11 M12; M21 M22];
% setting diagonal entries to 1    
    Mscale(1:193:end)=1;

% Rscale is the limit of R(:,:,nsub)./R(:,:,nsub+1) with level=1
    Rscale=[ones(64) 2*ones(64);0.5*ones(64) ones(64)];
  end
  
  for level=1:nsub
    [z,nz,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref);  
    %MK=MKmatinit(z,nz,kappa,awzp,96);
    MK=MKmatinit2(z,nz,kappa,awzp,96,nsub,level,npan0,iref);
   
    MAT=eye(192)+MK;
    if level==1                     %  Initializer for R
      R=myinv(MAT(starL,starL));
      if theta>=pi/2
      iter=0;
      myerr=1;
%     scale back 2^nmax times and then run recursion
      t=theta*2/pi;
%       nmax=0;
%       if t==1,
%         nmax=44;
%       elseif t==1.1,
%         nmax=34;
%       elseif t==1.2,
%         nmax=44;
%       end
      if nmax>0,
        MAT=MAT./Mscale.^nmax;
        R=R./Rscale.^(nmax+1);
      end
% now run fixed point iteration
      while myerr>2*eps && iter<1000
	    Rold=R;
	    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL); 
        if iter<nmax
          MAT=MAT.*Mscale;
        end
        myerr=norm(R-Rold,'fro')/norm(R,'fro');
	    iter=iter+1;
      end
      disp(['Initializer iter = ',num2str(iter)])
      disp(['Initializer convergence = ',num2str(myerr)])
      end
    end
    if level >= prema
      Kstor(:,:,level-prema+1)=MK;
      Rstor(:,:,level-prema+1)=R;
    end
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  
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

  function [x,it,trueres]=myGMRESR(A,R,b,n,m,tol)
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

  function MK=MKmatinit(z,nz,kappa,awzp,N)
% *** 4 kernels for 2x2 integral equation system ***
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  for m=1:N
    zm=z(m)-z;
    zm0=conj(zm)./zm;
    K11(:,m)= 0.25*real(nz(m)*(3+nz(m)^2*zm0)./zm) ...
	     -0.5*kappa(m)*real(nz(m).^2.*zm0);	      
    K12(:,m)=-0.25*real(nz(m).^2.*zm0);
    K21(:,m)= 0.25*real(nz(m)*(3*nz-nz(m)^2*(conj(nz)-2*nz.*zm0))./zm.^2) ...
	     +0.5*kappa(m)*real(nz(m)^2*(conj(nz)-nz.*zm0)./zm);
    K22(:,m)=0.25*real(nz(m)^2*(conj(nz)-nz.*zm0)./zm);
  end
% *** correct diagonal terms ***
  K11(1:N+1:end)=0.5*kappa;
  K12(1:N+1:end)=0.25;
  K21(1:N+1:end)=0.25*kappa.^2;
  K22(1:N+1:end)=0.5*kappa;
  
% assemble matrix blocks  
  MK=[K11, K12; K21, K22]; 
% multiply by the weights  
  W=awzp(:,ones(1,N)).';
  W=repmat(W,2,2);
  MK=MK.*W;
  MK=2/pi*MK;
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
  if panlen<1e-9,
      K11(1:N/2,1:N/2)=0;
      K11(N/2+1:N,N/2+1:N)=0;
      K12(1:N/2,1:N/2)=0.25;
      K12(N/2+1:N,N/2+1:N)=0.25;
  end
  
  if panlen<1e-13,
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
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;
%
%
%
  function [z,nz,wzp,awzp]=zcloseinit(theta,a,b,T,W)  
  cc=(b-a)/2;
  s=T*cc+(a+b)/2;
  w=W*cc;
  
  z=zfunc(s,theta) ;
  zp=zpfunc(s,theta);
% *************************************************
  nz=-1i*zp./abs(zp);
  wzp=w.*zp;
  awzp=w.*abs(zp);
%
%
%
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
%
%
%
  function [sinter,sinterdiff,npanfin]=panelinit(nsub,npan,k1,k2)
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

  % break the mid 2*k1 panels into k2 panels
  npanfin=npan+2*nsub+k2-2*k1;
  c=sinterdiff(nsub+npan/2)*2*k1/k2;
  sinterdiff=[sinterdiff(1:nsub+npan/2-k1); c*ones(k2,1); ...
      sinterdiff(nsub+npan/2+1+k1:end)];
%   sinterdiff(nsub+npan/2-1)
%   pause
  a=sinter(nsub+npan/2+1-k1)+c*(1:k2-1)';
  sinter=[sinter(1:nsub+npan/2+1-k1); a; sinter(nsub+npan/2+1+k1:end)]; 
%
%
%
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
  %wcmpH=A.'\r/1i/cc-wzp./(zsc-ztg).^2/1i;
  wcmpH=A.'\r/1i/cc;
  %wcmpS=A.'\s/1i/cc.^2-wzp./(zsc-ztg).^3/1i;
  wcmpS=A.'\s/1i/cc.^2;
  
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
%
%
%
  function [IP1,IP2,LT]=IPinit3232
% interpolation from two 16 Gauss-Legendre nodes on two panels
% to 32 Gauss-Legendre nodes on a single large panel by merging
% two children panels.
  IP3232=zeros(32);
  T=Tinit16;
  LT=legepols(T,15);
  LT=inv(LT);
  
  T32=Tinit32;

  Tl=2*T32(1:16)+1;
  IP1=legepols(Tl,15);

  Tr=2*T32(17:32)-1;
  IP2=legepols(Tr,15);
  
%  IP3232(1:16,1:16)=A11/A;  
%  IP3232(17:32,17:32)=A22/A;
%   T2=[T-1;T+1]/2;
%   for k=0:15,
%     norm(T32.^k-IP3232*T2.^k)/norm(T32.^k)
%   end
  
  function Pbc=Pbcinit(IP)
  Pbc=blkdiag(IP,rot90(IP,2));

  function Pbc=Poper(IP)
  Pbc=blkdiag(eye(16),IP,rot90(IP,2),eye(16));

  function nsub=nsubinit(theta)
  t=2*theta/pi;
  if t<2/3
    nsub=14;
  elseif t<= 0.7
    nsub=15;
  elseif t<= 0.8
    nsub=round(15+20*(t-0.7));
  elseif t<= 0.9
    nsub=round(17+20*(t-0.8));
  elseif t<=1
    nsub=round(19+30*(t-0.9));
  elseif t<=1.1
    nsub=round(22+40*(t-1));
  elseif t<=1.2
    nsub=round(26+60*(t-1.1));
  elseif t<=1.3
    nsub=round(32+50*(t-1.2));
  elseif t<=1.4
    nsub=round(37+40*(t-1.3));
  elseif t<=1.5
    nsub=round(41+50*(t-1.4));
  elseif t<=1.6
    nsub=round(46+60*(t-1.5));
  elseif t<=1.7
    nsub=round(52+60*(t-1.5));
  else
    error('This angle is not investigated')
  end
    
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
%
%
%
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
%
%
%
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
%
%
  function [wcmpL,wcmpC,wcmpH,wcmpS]=wLCHSinit(a,b,ztg,zsc,nz,wzp,awzp,io)
% *** zt is target vector in transformed plane ***
  Ng=length(zsc);
  cc=(b-a)/2;
  zt=(ztg-(b+a)/2)/cc;
  zsctr=(zsc-(b+a)/2)/cc;

  c1=(1-(-1).^(1:Ng))./(1:Ng);
  c2=-(1/(1-zt)+(-1).^(0:Ng-1)/(1+zt));
  c3=-0.5*(1/(1-zt)^2+(-1).^(1:Ng)/(1+zt)^2)...
    -0.25*(0:Ng-1).*(1:Ng).*(1/(1-zt)+(-1).^(1:Ng)/(1+zt));
  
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
  fpp=zeros(Ng,1); % fpp(k+1)=\int_{-1}^1 p"_k(z)/(z-zt) dz 
  q=zeros(Ng,1);   % q(k+1)=\int_{-1}^1 p_k(z)*log(z-zt) dz 

  f(1)=upp-loo;
  f(2)=2+zt*f(1);
  fp(2)=f(1);

  for k=1:Ng-1,
    f(k+2)  =( (2*k+1)*zt*f(k+1)-k*f(k) )/(k+1);
  end

  q(1)=2*upp-(zt+1)*f(1)-2;
  for k=1:Ng-1,
    q(k+1)=(f(k)-f(k+2))/(2*k+1);
  end

  for k=1:Ng-2,
    fp(k+2) =(2*k+1)*f(k+1)+fp(k);
    fpp(k+2)=(2*k+1)*fp(k+1)+fpp(k);
  end
% Now add corrections so that fp(k+1)=\int_{-1}^1 p_k(z)/(z-zt)^2 dz
% with p_k the Legendre polynomial of degree k.
  fp=fp+c2.'; 
% Now add corrections so that fpp(k+1)=\int_{-1}^1 p_k(z)/(z-zt)^3 dz
  fpp=0.5*fpp+c3.';

  U=legepols(zsctr,Ng-1);
  U=U.';
  wcmpL=imag(U\q*cc.*conj(nz))./awzp-log(abs((zsc-ztg)/cc));
  wcmpC=U\f(1:Ng)/1i-wzp./(zsc-ztg)/1i;
  %wcmpH=U\fp/1i/cc-wzp./(zsc-ztg).^2/1i;
  %wcmpS=U\fpp/1i/cc.^2-wzp./(zsc-ztg).^3/1i; 
  wcmpH=U\fp/1i/cc;
  wcmpS=U\fpp/1i/cc.^2;  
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