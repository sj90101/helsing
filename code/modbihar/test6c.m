  function u=test6c(iref)
% **************************************************
% *** Dirichlet problems of the biharmonic         * 
% *** equation on a curve with corners             *
% *** refined coarse mesh and field evaluation     *
% **************************************************
  close all
  format short E
  format compact
% *** User specified quantities ********************
  testfun(0,1);  % initialize testfun by fixing the source points
  theta=pi/4;    % corner opening angle
  npan0=20;      % number of un-refined coarse panels
  %iref=8;        % coarse mesh refinement towards corner vertex
  nsub=20;       % number of subdivisions
  dlim1=1;       % closeness parameter for 16-point quadrature
  ngr=300;       % field evaluation at ngr^2 points
  xylim=[-0.1 1.1 -0.5353 0.5353];  % computational domain
  ztarg=0.3+0.1i; % one testing point for obtaining optimal nsub
  uref=testfun(ztarg);
% **************************************************
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc=Pbcinit(IP);
  PWbc=Pbcinit(IPW);
  Pbc2=blkdiag(Pbc,Pbc);
  PWbc2=blkdiag(PWbc,PWbc);
%
% *** Panels, points, and weights ***
  [sinter,sinterdiff,npan]=panelinit(iref,npan0);
  [s,z,zp,nz,wzp,kappa,awzp,zinter,np]=zinit(theta,sinter,sinterdiff,T,W,npan);
  ntot=2*np;
  [xg,yg,zg,ngrtot]=targinit(xylim,ngr);
%
% *** The M_coa^{\circ} and K_coa^{\circ} matrices are set up ***
  Mcirc=MKmatinit(z,zp,kappa,awzp,np);
  starind=[np-31:np 1:32 2*np-31:2*np np+1:np+32];
  Mcirc(starind,starind)=zeros(128);
%
% *** Construct the right hand side ***
  [g,gx,gy]=testfun(z);
  gn=(gx.*imag(zp)-gy.*real(zp))./abs(zp);
  rhs=2*[g;gn];  
%  
% *** Recursion for the R matrix ***
  starL=[17:80 113:176];
  circL=[1:16 81:112 177:192];
% iterate to find the optimal nsub which achieves minimal residual  
%   rerrmin=1;
%   for nsub=10:30,
%   prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub);
%   nse=nsub-prema+1;
%   [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc2,PWbc2,nsub,prema,nse,npan0, ...
% 			iref,starL,circL);
%   RG=speye(ntot);
%   RG(starind,starind)=R;  
% %
% % *** Solving main linear system ***
%   [rhotilde,iter,trueres]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
%   rhohat=RG*rhotilde;
%   rho1=rhohat(1:np);
%   rho2=rhohat(np+1:2*np)+2*kappa.*rhohat(1:np);
%   
%   ucomp=regueval(ztarg,z,nz,wzp,awzp,rho1,rho2);
%   rerr = abs(ucomp-uref);
%   if rerrmin>rerr,
%       rerrmin = rerr
%       nsubmin = nsub
%   end
%   disp(['GMRES iter RCIP = ',num2str(iter)])
%   end
%   rerrmin
%   nsubmin
%   pause
% 
% % rerun with the optimal nsub to compute the solution  
%   nsub = nsubmin;
  disp(['nsub = ',num2str(nsub)])
  prema=min(nsub-ceil(log2(sum(awzp(1:16))/min(abs(zg)))),nsub)
  nse=nsub-prema+1;
  [R,Rstor,Kstor]=Rcomp(theta,T,W,Pbc2,PWbc2,nsub,prema,nse,npan0, ...
			iref,starL,circL);
  RG=speye(ntot);
  RG(starind,starind)=R;  
%
% *** Solving main linear system ***
  [rhotilde,iter,trueres]=myGMRESR(Mcirc,RG,rhs,ntot,100,eps);
  disp(['GMRES iter RCIP = ',num2str(iter)]) 
%
% *** Construction of fine grid ***
  [sinterfin,sinterdifffin,npanfin]=panelinit(nse+iref,npan0);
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
    MAT(starL,starL)=pinv(Rstor(:,:,k));
    tmp=Pbc2L*rhot;
    
%     reps = 1e-12;
%     [tmp2,res]=myls(MAT,tmp,reps);
    rhot=tmp-Kcirc*(MAT\tmp);
%    rhot=tmp-Kcirc*tmp2;
    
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
  rhohat=RG*rhotilde;
  rho1=rhohat(1:np);
  rho2=rhohat(np+1:2*np)+2*kappa.*rhohat(1:np);
  rho2fin=rho2fin+2*kappafin.*rho1fin;
%   np
%   npfin
%   figure
%   semilogx(s,rho1,'r')
%   figure
%   semilogx(s,rho2,'b')
%   drawnow
%   pause
%   figure
%   semilogx(sfin,rho1fin,'r')
%   figure
%   semilogx(sfin,rho2fin,'b')
%   drawnow
%   pause
%
  uref=testfun(zg); % reference solution
  iout=Ineval(zg,theta,ngrtot);
  u=fieldcomp(rho1,rho2,z,nz,wzp,awzp,zinter,rho1fin,rho2fin,zfin,nzfin, ...
	      wzpfin,awzpfin,zinterfin,zg,dlim1,ngrtot,iout,npan,npanfin);
%  The following 3 lines are for computing the domain Green's function
%   u=(uref-u);
%   ind=find(1-iout>0);
%   u=u(ind);
  fieldplot(u,z,xg,yg,xylim,ngr)    
%   ind = find((1-iout).*abs(u-uref)>1d-4);
%   length(ind)
%   for i=ind',
%       i
%       min(abs(zg(i)-z))
%       figure
%       plot(s,K2targ(zg(i)-z,nz,wzp),'r')
%       figure
%       plot(real(z),imag(z),'r',real(zg(i)),imag(zg(i)),'b*')
%       pause
%   end
  errplot((1-iout).*u,(1-iout).*uref,xg,yg,xylim,ngr)

  function a1=fieldcomp(rho1,rho2,z,nz,wzp,awzp,zinter,rho1fin,rho2fin, ...
      zfin,nzfin,wzpfin,awzpfin,zinterfin,zg,dlim1,ngrtot,iout,npan,npanfin)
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
  a1=zeros(ngrtot,1);
%
  disp(['List1 starts, target points = ',num2str(length(mylist1))])
  for k=mylist1
    a1(k)=regueval(zg(k),z,nz,wzp,awzp,rho1,rho2);
  end
  disp(['List2 starts, target points = ',num2str(length(mylist2))])
  for k=mylist2
    a1(k)=speceval(zg(k),z,nz,wzp,awzp,zinter,rho1,rho2,dlim1,panlen,npan,0);
  end
  disp(['List3 starts, target points = ',num2str(length(mylist3))])
  for k=mylist3
    a1(k)=speceval(zg(k),zfin,nzfin,wzpfin,awzpfin,zinterfin,rho1fin, ...
		   rho2fin,dlim1,panlenfin,npanfin,0);
  end
  a1(iout==1)=mean(a1(kvec)); % outside values set to something
  
  function a1=regueval(zt,z,nz,wzp,awzp,rho1,rho2)
  a1=rho1.'*K1targ(z-zt,nz,wzp)+rho2.'*K2targ(z-zt,nz,wzp);
  a1=(a1+rho2.'*awzp*0.25)/pi;

  function a1=speceval(zt,z,nz,wzp,awzp,zinter,rho1,rho2,dlim1,panlen,npan,io)
  a1=0;
  for k=1:npan
    myind=(k-1)*16+(1:16);
    zs=z(myind);
    nzs=nz(myind);
    wzps=wzp(myind);
    awzps=awzp(myind);
    rho1s=rho1(myind);
    rho2s=rho2(myind);
    d=min(abs(zs-zt))/panlen(k);
    if d>dlim1
      a1=a1+regueval(zt,zs,nzs,wzps,awzps,rho1s,rho2s);
    else
      [CauC,HypC]=wCHinit(zinter(k),zinter(k+1),zt,zs,wzps,io);
      tmp=rho1s.'*K1targClose(CauC,HypC,zs-zt,nzs,wzps) ...
	 +rho2s.'*K2targClose(CauC,zs-zt,nzs,wzps);
%       if min(abs(zs-zt))<1e-3
%           figure
%           tmp1 = K2targClose(CauC,zs-zt,nzs,wzps);
% 
%           plot(tmp1,'r.')
%           hold on
%           tmp2=K2targ(zs-zt,nzs,wzps);
%           
%           plot(tmp2,'b+')
%           zmn = (zs-zt)./abs(zs-zt);
%           tmp3=-0.5*(real(conj(nzs).*zmn)).^2;
%           
%           figure;hold on;
%           plot(tmp,'g*')
%           tmp4=abs(wzps);
%           plot(tmp4,'r.')
%           figure
%           plot(real(zs),imag(zs),'r.',real(zt),imag(zt),'b*')
%           [tmp1, tmp2, tmp3, tmp4]
%           pause
%       end
      a1=a1+(tmp+rho2s.'*awzps*0.25)/pi;
    end
  end

  function K1=K1targ(zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=real((f1a./zm.^2+0.5./zm).*wzp/1i);

  function K2=K2targ(zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2=f2.*real(wzp./zm/1i);
  
  function K1=K1targClose(CauC,HypC,zm,nz,wzp)
  f1a=0.5*real(conj(nz).*zm).*nz;
  K1=K1targ(zm,nz,wzp)+real(f1a.*HypC)+0.5*real(CauC);

  function K2=K2targClose(CauC,zm,nz,wzp)
  f2=-0.5*real(conj(nz).*zm);
  K2=K2targ(zm,nz,wzp)+f2.*real(CauC);
  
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
  title('${\rm Log}_{10}$ of estimated error in $u({\bf x})$', ...
	'Interpreter','LaTeX')
  xlabel('$x_1$','Interpreter','LaTeX')
  ylabel('$x_2$','Interpreter','LaTeX')
  axis(xylim)
  axis equal
  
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
%  plot(real(z),imag(z),'Color',[1 1 1])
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
  drawnow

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
				 npan0,iref,starL,circL)
  Rstor=zeros(128,128,nse);
  Kstor=zeros(192,192,nse);
  for level=1:nsub
    [z,zp,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref);  
    MK=MKmatinit(z,zp,kappa,awzp,96);
    if level >= prema
      Kstor(:,:,level-prema+1)=MK;
      Rstor(:,:,level-prema+1)=R;
    end
    MAT=eye(192)+MK;
    if level==1
      TMP=MAT(starL,starL);
      myind=[27:38 91:102];     
      TMP(myind,myind)=eye(24);  % quick fix, stabilizes somewhat
      R=pinv(TMP);       
    end
    R=SchurBana(Pbc,PWbc,MAT,R,starL,circL);
  end
  
  function A=SchurBana(P,PW,K,A,starL,circL)
  starS=[17:48 81:112];
  circS=[1:16 49:80 113:128];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=pinv(K(circL,circL)-VA*K(starL,circL));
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

  function MK=MKmatinit(z,zp,kappa,awzp,N)
% *** 4 kernels for 2x2 integral equation system ***
  K11=zeros(N); K12=zeros(N); K21=zeros(N); K22=zeros(N);
  for m=1:N
    zm=z(m)-z;
    rn=(imag(zp(m))*real(zm)-real(zp(m))*imag(zm))/abs(zp(m));
    rnp=(imag(zp).*real(zm)-real(zp).*imag(zm))./abs(zp);
    nunup=(imag(zp)*imag(zp(m))+real(zp)*real(zp(m)))./abs(zp)/abs(zp(m));
    rnrr=rn./(real(zm).^2+imag(zm).^2);
    rnrnrr=rn.*rnrr;
    rnprnrr=rnp.*rnrr;
%
    K11(:,m)=0.5*kappa(m)+(rnrr-kappa(m)).*rnrnrr;
    K12(:,m)=0.25-0.5*rnrnrr;
    K21(:,m)=((4*rnprnrr-3*nunup).*rnrr+2*(nunup-rnprnrr)*kappa(m)).*rnrr;
    K22(:,m)=(nunup-rnprnrr).*rnrr;  
  end
% *** correct diagonal terms ***
  K11(1:N+1:end)=0.5*kappa;
  K12(1:N+1:end)=0.25;
  K21(1:N+1:end)=0.25*kappa.^2;
  K22(1:N+1:end)=0.5*kappa;
  W=awzp(:,ones(1,N)).';
  MK=[K11.*W, K12.*W; K21.*W, K22.*W]; % assemble the matrix blocks
  MK=2/pi*MK;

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

  function [z,zp,kappa,awzp]=zlocinit(theta,T,W,nsub,level,npan0,iref)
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

  function [f,fx,fy]=testfun(z,testfunini)
% *** the fundamental solution of the biharmonic equation in 2D ***
    persistent zs ns q
    if nargin==2
      ns = 5;
      theta = 2*pi*((0:ns-1)+0.4*rand(1,ns))/ns;
      zs = 0.5+0.8*exp(1i*theta);
      q = rand(1,ns);
% the following 3 lines are for computing domain Green's function
%       ns=1;
%       q=1;
%       zs=0.5;
      return
    end
    
    f = zeros(size(z));
    if nargout >1, fp = zeros(size(z)); end
    
    for i=1:ns
      r2 = abs(z-zs(i)).^2;
      f = f+q(i)*r2.*log(r2);
      if nargout > 1,
        fp =fp+q(i)*2*(z-zs(i)).*(log(r2)+1);
      end
    end

    if nargout>1
      fx= real(fp);
      fy= imag(fp);
    end
    
