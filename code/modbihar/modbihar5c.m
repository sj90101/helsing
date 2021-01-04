  function modbihar5c
% *****************************************************
% *** Last modified by Shidong Jiang on August 14, 2017*
% *** Dirichlet problems of the modified biharmonic   * 
% *** equation on a curve with corners                *
% *** refined coarse mesh and close evaluation        *
% *** of both the potential and the field             *
%
% prema: This parameter determines the degree to which "rho" is
%      reconstructed on the fine grid. If one wants to study
%      asymptotics of rho, then set 
%        "prema=2". 
%      The original purpose of "prema" is savings when working with 
%      "list3", in which case "prema" should be set to
%        "prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub)".
%
% *** changed wLCHSinit, use Legendre polynomials     
% *** instead of monomials    
% *****************************************************
  close all
  format short E
  format compact
% *** User specified quantities ********************
  testfun(0,0,1);  % initialize testfun by fixing random source points
  lambda=2.0e0;  % parameter in the modified biharmonic equation
  theta=pi/2;    % corner opening angle
  npan0=26;      % number of un-refined coarse panels
  iref=6;        % coarse mesh refinement towards corner vertex
  nsub=nsubinit(theta) % number of RCIP subdivisions
  prema=2;         % see explanation above
  dlim1=1.0;       % closeness parameter for 16-point quadrature
  ngr=300;       % field evaluation at ngr^2 points
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain
  ztarg = 0.3+0.1i; % one testing point for obtaining optimal nsub
  [uref,uzref]=testfun(ztarg,lambda); % reference solution at ztarg
  
% **************************************************

  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  Pbc2=blkdiag(Pbc,Pbc);
  PWbc2=blkdiag(PWbc,PWbc);

  sidiloc=[1;0.5;0.5;0.5;0.5;1];
  LogCloc=LogCinit(sidiloc,T,W,6,96,0);
%
% *** Panels, points, and weights ***
  k1=12;
  k2=31;
  [sinter,sinterdiff,npan]=panelinit(iref,npan0,k1,k2);
  [s,z,zp,nz,wzp,kappa,awzp,zinter,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
%   plot(s,kappa)
%   pause
  ntot=2*np;
  [xg,yg,zg,ngrtot]=targinit(xylim,ngr);
%
% *** The whole interaction matrix M_coa^{\circ} is set up ***
  LogC=LogCinit(sinterdiff,T,W,npan,np,1);
  Mcirc=MKmatinit(LogC,z,zp,kappa,awzp,sinterdiff,lambda,np);
  starind=[np-31:np 1:32 2*np-31:2*np np+1:np+32];
  Mcirc(starind,starind)=zeros(128);
%
% *** Construct the right hand side ***
  [g,gz]=testfun(z,lambda);
  gn=real(conj(nz).*gz);
  rhs=[g;gn];  
%  
% *** Recursion for the R matrix ***
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
% iterate to find the optimal nsub which achieves minimal residual  
  rerrmin=1;
  for nsub=15:25,
  %prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub);
  nse=nsub-prema+1;
  [R,Rstor,Kstor]=Rcomp(theta,lambda,LogCloc,T,W,Pbc2,PWbc2,nsub,...
			prema,nse,npan0,iref,starL,circL);
  RG=speye(ntot);
  RG(starind,starind)=R;  
%
% *** Solving main linear system ***
  [rhotilde,iter,trueres]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
  
  rhohat=RG*rhotilde;
  rho1=rhohat(1:np);
  rho2=rhohat(np+1:2*np)+2*kappa.*rhohat(1:np);
  
  [ucomp,uzcomp]=regueval(lambda,ztarg,z,nz,awzp,rho1,rho2);
  rerr = abs(ucomp-uref);
  if rerrmin>rerr,
      rerrmin = rerr
      nsubmin = nsub
  end
  disp(['GMRES iter RCIP = ',num2str(iter)])
  end
  rerrmin
  nsubmin
  pause
  
% rerun with the optimal nsub to compute the solution  
  nsub = nsubmin;
  disp(['nsub = ',num2str(nsub)])
  %prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub);
  nse=nsub-prema+1;
  [R,Rstor,Kstor]=Rcomp(theta,lambda,LogCloc,T,W,Pbc2,PWbc2,...
		      nsub,prema,nse,npan0,iref,starL,circL);
  RG=speye(ntot);
  RG(starind,starind)=R;  
%
% *** Solving main linear system ***
  [rhotilde,iter,trueres]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
  disp(['GMRES iter RCIP = ',num2str(iter)]) 
%
% *** Construction of fine grid ***
  [sinterfin,sinterdifffin,npanfin]=panelinit(nse+iref,npan0,k1,k2);
  [sfin,zfin,~,nzfin,wzpfin,kappafin,awzpfin,zinterfin,npfin]= ...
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
    %rhot=tmp-Kcirc*(MAT\tmp);
   
    
    myindL=[pts2-(k+2)*16+(1:16) pts2+(k+1)*16+(1:16)];
    rhofinloc([myindL 2*pts2+myindL])=rhot(circL);
    rhot=rhot(starL);
  end
  myindL=nse*16+1:(4+nse)*16;
  rhofinloc([myindL 2*pts2+myindL])=Rstor(:,:,1)*rhot;
  clear Kstor Rstor
  rhofin=zeros(2*npfin,1);
  rhofin(1:pts2)=rhofinloc(pts2+1:2*pts2);
  rhofin(pts2+(1:np-64))=rhotilde(33:np-32);
  rhofin(npfin-pts2+1:npfin)=rhofinloc(1:pts2);
  rhofin(npfin+1:npfin+pts2)=rhofinloc(3*pts2+1:4*pts2);
  rhofin(npfin+pts2+(1:np-64))=rhotilde(np+33:2*np-32);
  rhofin(2*npfin-pts2+1:2*npfin)=rhofinloc(2*pts2+1:3*pts2);
  rho1fin=rhofin(1:npfin);
  rho2fin=rhofin(npfin+1:2*npfin);
%
% *** Zoom of layer densities close to corner ***
  fh =  findobj('type','figure');
  nf = length(fh);
  figure(nf+1)
  myind=33:npfin/2;
  iind=myind(mod(myind,16)==1);
  
% least squares fit of rho2 using the second and the third panels  
%   ii=33:80;
%   i1=find(rho2fin(ii)>0);
%   i2=find(rho2fin(ii)<0);
%   assert(isempty(i1) || isempty(i2));
%   [P,S]=polyfit(log(sfin(ii)),log(abs(rho2fin(ii))),1);
%   y=sign(rho2fin(33))*exp(P(2))*sfin(1:96).^P(1);  
%   semilogx(sfin(myind),rho1fin(myind),'b', ...
%          sfin(iind),rho1fin(iind),'r.', ...
% 	     sfin(myind),rho2fin(myind),'r', ...
%          sfin(iind),rho2fin(iind),'b.')
  loglog(sfin(myind),abs(rho2fin(myind)),'r', ...
         sfin(iind),abs(rho2fin(iind)),'b.')
%         sfin(1:96),abs(y),'g',...
         

  title('Reconstruction of $\rho$ to the right of the corner', ...
	'Interpreter','LaTeX')
  grid on
  xlabel('distance to corner','Interpreter','LaTeX')
%  axis([1e-5 1 1e-2 1e3])
  hl=legend('$|\rho_1|$','$LS fit$','Location','NorthEast');
  set(hl,'Interpreter','LaTeX','FontSize',12)
  drawnow
%   disp(['least squares fit of panels 3-5 indicates that around the corner,'])
%   disp(['rho2 is about 1/s^alpha with alpha approximately equal to ', num2str(-P(1))])  
%
  rhohat=RG*rhotilde;
  rho1=rhohat(1:np);
  rho2=rhohat(np+1:2*np);
  
% *** plot out the original solutions ***
%   fh =  findobj('type','figure');
%   nf = length(fh);
%   figure(nf+1)
 
%   myind=1:np/2;
%   iind=find(mod(myind,16)==1);
% % least squares fit of rho2 using the second and the third panels  
%   ii=17:48;
%   i1=find(rho2(ii)>0);
%   i2=find(rho2(ii)<0);
%   assert(isempty(i1) || isempty(i2));
%   [P,S]=polyfit(log(s(ii)),log(abs(rho2(ii))),1);
%   y=sign(rho2(17))*exp(P(2))*s(1:48).^P(1);
% %  
%   loglog(s(myind),abs(rho2(myind)),'r',...
%          s(1:48),abs(y),'g',s(iind),abs(rho2(iind)),'b.')
%   text(s(iind(2))*1.1,abs(rho2(iind(2)))*1.2,num2str(iref))
%   hold on;    
%   title('Original $\rho$ to the right of the corner', ...
% 	'Interpreter','LaTeX')
%   grid on
%   xlabel('distance to corner','Interpreter','LaTeX')
%   %axis([1e-5 1 1e-2 1e3])
%   hl=legend('$\rho_2$','LS fit','Location','NorthEast');
%   set(hl,'Interpreter','LaTeX','FontSize',12)
%   drawnow
%   disp(['least squares fit of panels 2,3 indicates that around the corner,'])
%   disp(['rho2 is about 1/s^alpha with alpha approximately equal to ', num2str(-P(1))])
%   disp(['however, rho2 is always oscillatory on the fist panel'])
%   disp(['and this oscillation seems to be an essential feature'])
%   disp(['since manually replacing it by the least squares fit results in'])
%   disp(['NO accuracy at all for the solution of the PDE'])
%   disp(['press any key to continue or Ctr-C to stop the program'])
%   pause
%   
% least squares fit for the first panel, comment out to see the correct
% solution
%  rho2(1:16)=y(1:16);
  
%   fh =  findobj('type','figure');
%   nf = length(fh);
%   figure(nf+1)
%   myind=(np/2+1):np;
%   iind=myind(mod(myind,16)==0);
%   ii=(np-47):(np-16);
%   i1=find(rho2(ii)>0);
%   i2=find(rho2(ii)<0);
%   assert(isempty(i1) || isempty(i2));
%   [P,S]=polyfit(log(1-s(ii)),log(abs(rho2(ii))),1)
%   y=sign(rho2(np-16))*exp(P(2))*(1-s(np:-1:(np-47))).^P(1);
%   loglog(1-s(myind),abs(rho2(myind)),'r',...
%          1-s(np:-1:(np-47)),abs(y),'g',1-s(iind),abs(rho2(iind)),'b.')
%   %hold on;    
%   title('Original $\rho$ to the right of the corner', ...
% 	'Interpreter','LaTeX')
%   grid on
%   xlabel('distance to corner','Interpreter','LaTeX')
%   %axis([1e-5 1 1e-2 1e3])
%   hl=legend('$\rho_2$','LS fit','Location','NorthEast');
%   set(hl,'Interpreter','LaTeX','FontSize',12)
%   drawnow
  
  % least squares fit for the last panel
  %rho2(np:-1:np-15)=y(1:16);
%
  rho2=rho2+2*kappa.*rho1;

  rho2fin=rho2fin+2*kappafin.*rho1fin;
  [uref,uzref]=testfun(zg,lambda); % reference solution
  iout=Ineval(zg,theta,ngrtot);
  [u,uz]=fieldcomp(lambda,rho1,rho2,z,nz,wzp,awzp,zinter,rho1fin,rho2fin,...
		   zfin,nzfin,wzpfin,awzpfin,zinterfin,zg,dlim1,ngrtot,...
		   iout,npan,npanfin);
  %fieldplot(u,uz,z,xg,yg,xylim,ngr)
  errplot((1-iout).*u,(1-iout).*uref,(1-iout).*uz,(1-iout).*uzref, ...
	  xg,yg,xylim,ngr)
  
  % find the maximum distance from points with large errors to the boundary
  ind=find(abs((1-iout).*(uz-uzref))>5e-10);
  ntmp=length(ind);
  disp(['# of points with error greater than 5e-10 = ',num2str(ntmp)])
  dmax=0;
  for i=ind',
      d=min(abs(zg(i)-z));
      if d>dmax,
          dmax=d;
      end
  end
  fh =  findobj('type','figure');
  nf = length(fh);
  figure(nf+1)
  plot(real(z),imag(z),'b',real(zg(ind)),imag(zg(ind)),'r.',real(zinter),imag(zinter),'g*')
  disp(['the maximum distance from these points to the boundary is ',num2str(dmax)])
  
%
%
%  
%  function Ai=myinv(A)
%   np=length(A)/2;
%   A11=A(1:np,1:np);
%   A12=A(1:np,np+1:2*np);
%   A21=A(np+1:2*np,1:np);
%   A22=A(np+1:2*np,np+1:2*np);  
%   k12=norm(A12);
%   k21=norm(A21);
%   if k21/k12 > 1/eps
%     Ai=[inv(A11) zeros(np);-A22\A21/A11 inv(A22)];
%   else
%     Ai=inv(A);
%   end
%  Ai=inv(A);
%   
  function MATi=myinv(MAT)
% *** equation (9) in Henderson & Searle ***
  np=length(MAT)/2;
  A=MAT(1:np,1:np);
  U=MAT(1:np,np+1:2*np);
  V=MAT(np+1:2*np,1:np);
  D=MAT(np+1:2*np,np+1:2*np);  
  MATi=[  inv(A-U/D*V) -A\U/(D-V/A*U);
        -D\V/(A-U/D*V)   inv(D-V/A*U)];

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
%
%
%
  function [u,uz]=fieldcomp(lambda,rho1,rho2,z,nz,wzp,awzp,zinter,rho1fin,...
			    rho2fin,zfin,nzfin,wzpfin,awzpfin,zinterfin,...
			    zg,dlim1,ngrtot,iout,npan,npanfin)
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
    [u(k),uz(k)]=regueval(lambda,zg(k),z,nz,awzp,rho1,rho2);
  end
  disp(['List2 starts, target points = ',num2str(length(mylist2))])
  for k=mylist2
    [u(k),uz(k)]=speceval(lambda,zg(k),z,nz,wzp,awzp,zinter,rho1,rho2,...
		   dlim1,panlen,npan,0);
  end
  disp(['List3 starts, target points = ',num2str(length(mylist3))])
  for k=mylist3
    [u(k),uz(k)]=speceval(lambda,zg(k),zfin,nzfin,wzpfin,awzpfin,zinterfin,...
		   rho1fin,rho2fin,dlim1,panlenfin,npanfin,0);
  end
  u(iout==1)=mean(u(kvec)); % outside values set to something
  
  function [u,uz]=regueval(lambda,zt,z,nz,awzp,rho1,rho2)
  [K1,K2,K1z,K2z]=repkernels(zt,z,nz,lambda);
  u=awzp'*(rho1.*K1+rho2.*K2);
  u=u*2/pi;

  uz=awzp'*(rho1.*K1z+rho2.*K2z);
  uz=uz*2/pi;

  function [u,uz]=speceval(lambda,zt,z,nz,wzp,awzp,zinter,rho1,rho2,...
                       dlim1,panlen,npan,io)
  [u,uz]=regueval(lambda,zt,z,nz,awzp,rho1,rho2);
  for k=1:npan
    myind=(k-1)*16+(1:16);
    zs=z(myind);
    d=min(abs(zs-zt))/panlen(k);
    if d<dlim1
      nzs=nz(myind);
      wzps=wzp(myind);
      awzps=awzp(myind);
      rho1s=rho1(myind);
      rho2s=rho2(myind);

      [LogC,CauC,HypC,SupC]=wLCHSinit(zinter(k),zinter(k+1),zt,zs,...
                                     nzs,wzps,awzps,io);
      [K1C,K2C,K1zC,K2zC]=repkernelsclose(LogC,CauC,HypC,SupC,zt,zs,...
					  nzs,awzps,lambda);
      u=u+(rho1s.'*K1C+rho2s.'*K2C)*2/pi;
      uz=uz+(rho1s.'*K1zC+rho2s.'*K2zC)*2/pi;
    end
  end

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

  k0=besselk(0,z);
  k1=besselk(1,z);

  zk1=z.*k1;
  z2k0=z.^2.*k0;
    
  c0=k0+2./z.*k1-2./z.^2;
  c1=3*c0+zk1+1/2;
  c2=4*c0+zk1;
  c3=12*c0+5*zk1+z2k0+1;
  c4=24*c0+8*zk1+z2k0;
  c5=2*c0+zk1;

  ind = intersect(find(z<1e-2),find(z~=0)); % use asymptotic expansion for small z
  if ~isempty(ind)
    gamma=0.57721566490153286061;
    lnz=log(2./z(ind))-gamma;
    z2=z(ind).^2;
    z4=z2.^2;
    z6=z2.*z4;

    c0(ind) = -1/2+1/8*(lnz+3/4).*z2+1/96*(lnz+17/12).*z4+1/3072*(lnz+43/24).*z6;
    c1(ind) = -1/8*(lnz-1/4).*z2-1/32*(lnz+13/12).*z4-1/3072*(5*lnz+191/24).*z6;
    c2(ind) = -1+1/8*z2-1/48*(lnz+11/12).*z4-1/768*(lnz+37/24).*z6;
    c3(ind) = -1/8*z2+1/16*(lnz+7/12).*z4+1/768*(5*lnz+161/24).*z6;
    c4(ind) = -4+1/4*z2-1/48*z4+1/384*(lnz+25/24).*z6;
    c5(ind) = -1/4*(lnz+1/4).*z2-1/24*(lnz+7/6).*z4-1/512*(lnz+13/8).*z6;
  end

  K1=-rnu./r2.*c1+rnu3./r4.*c2;
  K2=(-0.5+rnu2./r2).*c0;

  K1z = (-nz.*c1+3*nz.*rnu2./r2.*c2 + zm.*rnu./r2.*c3 -zm.*rnu3./r4.*c4)./r2;    
  K2z = (2*rnu.*nz.*c0 + 0.5*zm.*c5 -zm.*rnu2./r2.*c2)./r2;

%
%
%
  function [K1C,K2C,K1zC,K2zC]=repkernelsclose(LogC,CauC,HypC,SupC,ztarg,zs,...
					       nz,awzp,lambda)
% corrections for near-field evaluation
  zm = ztarg-zs;
  r1=abs(zm);
  r2=r1.*r1;
  r4=r2.*r2;
  r6=r2.*r4;

  rnu=real(conj(nz).*zm);
  rnu2=rnu.*rnu;
  rnu3=rnu.*rnu2;

  z=lambda*r1;

  % Now find the logarithmic part of the kernels
  k0lg=real(-besselj(0,1i*z)); % log part of besselk(0,z)
  k1lg=real(-1i*besselj(1,1i*z)); % log part of besselk(1,z)
    
  zk1lg=z.*k1lg;
  z2k0lg=z.^2.*k0lg;
    
  c0lg=(k0lg+2./z.*k1lg);
  c1lg=(3*c0lg+zk1lg)./r2;
  c2lg=(4*c0lg+zk1lg)./r4;
  c3lg=(12*c0lg+5*zk1lg+z2k0lg)./r4;
  c4lg=(24*c0lg+8*zk1lg+z2k0lg)./r6;
  c5lg=(2*c0lg+zk1lg)./r2;

  c0lg=c0lg./r2;

  ind = find(z<1e-2); % use asymptotic expansion for small z
  if ~isempty(ind)
    z2=z(ind).^2;
    z4=z2.^2;
    z6=z2.*z4;

    c0lg(ind) = -lambda^2/8*(1+z2/12+z4/384+z6/23040);
    c1lg(ind) = lambda^2/8*(1+z2/4+5*z4/384+7*z6/23040);
    c2lg(ind) = lambda^4/48*(1+z2/16+z4/640+z6/46080);
    c3lg(ind) = -lambda^4/16*(1+5*z2/48+7*z4/1920+z6/15360);
    c4lg(ind) = -lambda^6/384*(1+z2/20+z4/960+z6/80640);
    c5lg(ind) = lambda^2/4*(1+z2/6+z4/128+z6/5760);
  end

  f1a=-0.5*rnu.*nz;
  %K1=-rnu./r2.*c1+rnu3./r4.*c2;
  K1C=(-rnu.*c1lg+rnu3.*c2lg).*LogC.*awzp ...
      +real(f1a.*HypC)+(0.5-lambda^2/8*rnu2).*real(CauC);

  %K2=(-0.5+rnu2./r2).*c0;
  K2C=(-0.5*r2+rnu2).*c0lg.*LogC.*awzp + 0.5*rnu.*real(CauC);

  %K1z = (-nz.*c1+3*nz.*rnu2./r2.*c2 + zm.*rnu./r2.*c3 -zm.*rnu3./r4.*c4)./r2;    
  K1zlg = -nz.*c1lg+3*nz.*rnu2.*c2lg + zm.*rnu.*c3lg -zm.*rnu3.*c4lg;    
  %K2z = (2*rnu.*nz.*c0 + 0.5*zm.*c5 -zm.*rnu2./r2.*c2)./r2;
  K2zlg = 2*rnu.*nz.*c0lg + 0.5*zm.*c5lg -zm.*rnu2.*c2lg;

  K1zC=K1zlg.*LogC.*awzp...
      -lambda^2/8*(-2*zm+3*nz.*rnu+1/6*lambda^2*zm.*rnu2).*real(CauC)...
      +0.5*conj(HypC)-(0.5*nz+lambda^2/8*zm.*rnu).*real(nz.*HypC)...    
      -conj(rnu.*nz.*SupC);

  K2zC=K2zlg.*LogC.*awzp+0.5*(nz+0.25*lambda^2*zm.*rnu).*real(CauC)...
      +0.5*rnu.*conj(HypC);
%
%
%
  function fieldplot(u,uz,z,xg,yg,xylim,ngr)
  F1=zeros(ngr);
  for k=1:ngr
    F1(1:ngr,k)=u((k-1)*ngr+(1:ngr));
  end
  fh =  findobj('type','figure');
  nf = length(fh);
  figure(nf+1)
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
  fh =  findobj('type','figure');
  nf = length(fh);
  figure(nf+1)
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
  fh =  findobj('type','figure');
  nf = length(fh);
  figure(nf+1)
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
  fh =  findobj('type','figure');
  nf = length(fh);
  figure(nf+1)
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
%
%
%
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
  
  function [R,Rstor,Kstor]=Rcomp(theta,lambda,LogC,T,W,Pbc,PWbc,...
				 nsub,prema,nse,npan0,iref,starL,circL)
  Rstor=zeros(128,128,nse);
  Kstor=zeros(192,192,nse);

  for level=1:nsub
    [z,zp,kappa,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan0,iref);  
    MK=MKmatinit(LogC,z,zp,kappa,awzp,sidi,lambda,96);
    MAT=eye(192)+MK;

    if level==1
      R=myinv(MAT(starL,starL));
      iter=0;
      myerr=1;
%      for k=1:1000
      while myerr>2*eps && iter<1000
	    Rold=R;
	    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);      
	    iter=iter+1;
      end
      myerr=norm(R-Rold,'fro')/norm(R,'fro');
      disp(['Initializer error = ',num2str(myerr)])
    end
    
    if level >= prema
      Kstor(:,:,level-prema+1)=MK;
      Rstor(:,:,level-prema+1)=R;
    end  
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
%
%
%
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
%
%
%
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
%
%
%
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
%
%
%
  function MK=MKmatinit(LogC,zs,zp,kappa,awzp,sinterdiff,lambda,N)
% Construct the full interaction matrix for the first Dirichlet
% problem (i.e., u and du/dn are specified on the boundary)
% of the modified biharmonic equation.
% K11 = K1 = G_2, K12 = K2 = G_1, where G_1 and G_2 are
% the kernels defined in S. Jiang et al. 2013 JCP paper.
% K21 = \partial K1/ \partial n_x,
% K22 = \partial K2/ \partial n_x.

% Johan's kernel splitting quadrature for logarithmically singular
% integrals is used.

  K11=zeros(N);K12=zeros(N);K21=zeros(N);K22=zeros(N);

  for m=1:N
    zm=zs(m)-zs.';
    
    r1=abs(zm);
    r2=r1.*r1;
    r4=r2.*r2;

    rnu=(imag(zp)'.*real(zm)-real(zp)'.*imag(zm))./abs(zp)';
    rnu2=rnu.*rnu;
    rnu3=rnu.*rnu2;

    rnux=(imag(zp(m))*real(zm)-real(zp(m))*imag(zm))/abs(zp(m));
    nunux=(imag(zp)'*imag(zp(m))+real(zp)'*real(zp(m)))./abs(zp)'/abs(zp(m));

    z=lambda*r1;

    k0=besselk(0,z);
    k1=besselk(1,z);
    
    zk1=z.*k1;
    z2k0=z.^2.*k0;
    
    c0=k0+2./z.*k1-2./z.^2;
    c1=3*c0+zk1+1/2;
    c2=4*c0+zk1;
    c3=12*c0+5*zk1+z2k0+1;
    c4=24*c0+8*zk1+z2k0;
    c5=2*c0+zk1;

    ind = intersect(find(z<1e-2),find(z~=0)); % use asymptotic expansion for small z
    if ~isempty(ind)
      gamma=0.57721566490153286061;
      lnz=log(2./z(ind))-gamma;
      z2=z(ind).^2;
      z4=z2.^2;
      z6=z2.*z4;

      c0(ind) = -1/2+1/8*(lnz+3/4).*z2+1/96*(lnz+17/12).*z4+1/3072*(lnz+43/24).*z6;
      c1(ind) = -1/8*(lnz-1/4).*z2-1/32*(lnz+13/12).*z4-1/3072*(5*lnz+191/24).*z6;
      c2(ind) = -1+1/8*z2-1/48*(lnz+11/12).*z4-1/768*(lnz+37/24).*z6;
      c3(ind) = -1/8*z2+1/16*(lnz+7/12).*z4+1/768*(5*lnz+161/24).*z6;
      c4(ind) = -4+1/4*z2-1/48*z4+1/384*(lnz+25/24).*z6;
      c5(ind) = -1/4*(lnz+1/4).*z2-1/24*(lnz+7/6).*z4-1/512*(lnz+13/8).*z6;
    end
    
    t1=-rnu./r2;
    t2=rnu3./r4;
    K11(m,:) = t1.*c1+t2.*c2;
    
    t0=-1/2+rnu2./r2;
    K12(m,:) = t0.*c0;

    t3=-nunux;
    t4=3*nunux.*rnu2./r2;
    t5=rnux.*rnu./r2;
    t6=-rnux.*rnu3./r4;
    K21(m,:) = (t3.*c1 + t4.*c2 + t5.*c3 + t6.*c4)./r2;    
    
    t7=2*rnu.*nunux;
    t8=rnux/2;
    t9=-rnux.*rnu2./r2;
    K22(m,:) = (t7.*c0 + t8.*c5 + t9.*c2)./r2;
    
    myind = find(LogC(m,:));
    % Now find the logarithmic part of the kernels
    k0lg=real(-besselj(0,1i*z(myind))); % log part of besselk(0,z)
    k1lg=real(-1i*besselj(1,1i*z(myind))); % log part of besselk(1,z)
    
    zk1lg=z(myind).*k1lg;
    z2k0lg=z(myind).^2.*k0lg;
    
    c0lg=k0lg+2./z(myind).*k1lg;
    c1lg=3*c0lg+zk1lg;
    c2lg=4*c0lg+zk1lg;
    c3lg=12*c0lg+5*zk1lg+z2k0lg;
    c4lg=24*c0lg+8*zk1lg+z2k0lg;
    c5lg=2*c0lg+zk1lg;
    
    ztmp = z(myind);
    ind = intersect(find(ztmp<1e-2),find(ztmp~=0)); % use Taylor expansion for small z
    if ~isempty(ind)
      z = ztmp(ind);
      z2 = z.^2;
      z4 = z2.^2;
      z6 = z2.*z4;
      
      c0lg(ind) = -z2/8.*(1+z2/12+z4/384+z6/23040);
      c1lg(ind) = z2/8.*(1+z2/4+5*z4/384+7*z6/23040);
      c2lg(ind) = z4/48.*(1+z2/16+z4/640+z6/46080);
      c3lg(ind) = -z4/16.*(1+5*z2/48+7*z4/1920+z6/15360);
      c4lg(ind) = -z6/384.*(1+z2/20+z4/960+z6/80640);
      c5lg(ind) = z2/4.*(1+z2/6+z4/128+z6/5760);
    end
    
    K11lg = t1(myind).*c1lg + t2(myind).*c2lg;

    K12lg = t0(myind).*c0lg;
    
    K21lg = ( t3(myind).*c1lg + t4(myind).*c2lg ...
        + t5(myind).*c3lg + t6(myind).*c4lg )./r2(myind);
    
    K22lg = ( t7(myind).*c0lg + t8(myind).*c5lg ...
        + t9(myind).*c2lg )./r2(myind);
    
    % adding the correction for the logarithmic singularity
    K11(m,myind) = K11(m,myind) + K11lg.*LogC(m,myind);
    K12(m,myind) = K12(m,myind) + K12lg.*LogC(m,myind);
    K21(m,myind) = K21(m,myind) + K21lg.*LogC(m,myind);
    K22(m,myind) = K22(m,myind) + K22lg.*LogC(m,myind);
  end
% diagonal terms
  K11(1:N+1:end) = 0;
  K12(1:N+1:end) = 0.25;
    
  tmp=-lambda^2/8*(log(lambda/2)+0.25+0.5772156649015328606);
  for m=1:N
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    K21(m,m)=-3/4*kappa(m)^2+tmp ...
        -lambda^2*( LogC(m,m)+log( dsd*abs(zp(m)) ) )/8;
  end
    
  K22(1:N+1:end) = 0.5*kappa;
% multiply by [I 0; 2Kappa I] from right so that 
% the diagonal term is the identity matrix.
  for m=1:N
    K11(:,m)=K11(:,m)+2*kappa(m)*K12(:,m);
    K21(:,m)=K21(:,m)+2*kappa(m)*K22(:,m);
  end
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
  function [s,z,zp,nz,wzp,kappa,awzp,zinter,np]=zinit(theta,sinter, ...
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

  function [z,zp,kappa,awzp,sidi]=zlocinit(theta,T,W,nsub,level,npan0,iref)
  denom=2^(nsub-level)*npan0*2^iref;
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
%  nz=-1i*zp./abs(zp);
  awzp=w.*abs(zp);
  kappa = (real(zp).*imag(zpp)-imag(zp).*real(zpp) )./abs(zp).^3;
  
  function zout=zfunc(s,theta)
  zout=sin(pi*s).*exp(1i*theta*(s-0.5));

  function zpout=zpfunc(s,theta)
  zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
  
  function zppout=zppfunc(s,theta)
  zppout=(2i*pi*theta*cos(pi*s)-(theta^2+pi^2)*sin(pi*s)).* ...
	 exp(1i*theta*(s-0.5));  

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
%
%
%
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
%
%
%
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
%
%
%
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
  function Pbc=Pbcinit(IP)
  Pbc=blkdiag(IP,rot90(IP,2));
%
%
%
  function Pbc=Poper(IP)
  Pbc=blkdiag(eye(16),IP,rot90(IP,2),eye(16));
%
%
%
  function nsub=nsubinit(theta)
  t=2*theta/pi;
  if t<2/3
    error('This angle is probably too small for the present program')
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

  function [f,fz]=testfun(ztarg,lambda,testfunini)
% *** the fundamental solution of the modified biharmonic equation in 2D ***
    persistent zs ns q
    if nargin==3
      ns = 5;
      theta = 2*pi*((0:ns-1)+0.4*rand(1,ns))/ns;
      zs = 0.5+0.8*exp(1i*theta);
      q = rand(1,ns);
      ns = 1;
      zs = -1.0;
      q = 1;
      return
    end
    
    f = zeros(size(ztarg));
    if nargout >1, fz = zeros(size(ztarg)); end
    
    for i=1:ns
        zi=ztarg-zs(i);
        r1=abs(zi);
        z=lambda*r1;

        f = f+q(i)*(log(r1)+besselk(0,z)); 
        if nargout > 1,
           fz =fz+q(i)*(zi./r1.^2-lambda*zi.*besselk(1,z)./r1);
        end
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
  U=inv(U.');
  wcmpL=imag(U*q*cc.*conj(nz))./awzp-log(abs((zsc-ztg)/cc));
  wcmpC=U*f(1:Ng)/1i-wzp./(zsc-ztg)/1i;
  wcmpH=U*fp/1i/cc-wzp./(zsc-ztg).^2/1i;
  wcmpS=U*fpp/1i/cc.^2-wzp./(zsc-ztg).^3/1i;
  
%   r=max(abs(wzp./(zsc-ztg).^3)./abs(wcmpS));
%   if r>1e7
%       min(abs(zsc-ztg))
%       r
%       pause
%   end
  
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
