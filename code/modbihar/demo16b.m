  function demo16b
% ****************************************************************
% *** Pure Steklov eigenvalue problem: square with side length 2 *
% *** Semi-analytic solution taken from Section 3.1 in:          *
% ***  Alexandre Girouard and Iosif Polterovich,                 *
% ***  "Spectral geometry of the Steklov problem",               *
% ***  J. Spectr. Theory, {\bf 7}, 321--359 (2017)               *
% *** Last changed 2017-08-28 by Johan Helsing                   *
% ****************************************************************
  close all
  format long
  format compact
  T=Tinit16;
  W=Winit16;
  [IP,IPW]=IPinit(T,W);
  Pbc =blkdiag(IP,IP);
  PWbc=blkdiag(IPW,IPW);
% ****************************************************************
  grp=5;          % number of eigenvalues to be found is 4*grp
  npan0=8;        % number of panels on square side (must be even)
  a=2;            % magnification factor
  nsub=70;        % number of recursion steps
  slope=-1.2;     % assumed steepest slope of eigenvalue flow
  tolsep=1e-10;   % tolerance for closely separated eigenvalues
% ****************************************************************
  nmbreig=4*grp;  
  refvals=mynewton2(grp); % results from semi-analytic formulas
  panlen=1/npan0;         % panel length in parameter
  npan=4*npan0;
  sinter=linspace(-2,2,npan+1)';
  sinterdiff=panlen*ones(npan,1);
  [z,awzp,nz,np,zinter]=zinit(sinter,sinterdiff,T,W,a,npan);
  Dprim=MAinit(z,nz,awzp);
  Soper=MLinitC(z,nz,awzp,zinter,npan,1);
  cpan=[npan0/2;3*npan0/2;5*npan0/2;7*npan0/2]; % panel number before corner
  izone=zeros(64,4);                            % corner indices
  for ic=1:4
    izone(:,ic)=(cpan(ic)-2)*16+1:(cpan(ic)+2)*16;
    Dprim(izone(:,ic),izone(:,ic))=0;     
    Soper(izone(:,ic),izone(:,ic))=0;         
  end
  [zloc,awzploc,nzloc,zinterloc]=zlocinit6(T,W,panlen,a);
  Dprimloc=MAinit(zloc,nzloc,awzploc);
  Sloc=MLinitC(zloc,nzloc,awzploc,zinterloc,6,0);
%
  eigvec=zeros(nmbreig,1);
  relerr=zeros(nmbreig,1);
  multvec=zeros(nmbreig,1);
  lmb1=0;
  mcM=geteig3(lmb1,Dprim,Soper,Dprimloc,Sloc,PWbc,Pbc,T,W,a,panlen, ...
		   izone,nsub,np);
  for k=1:nmbreig
    [eigvec(k),multvec(k),mcM,lmb1]=eigsearch(mcM,lmb1,slope,Dprim, ...
	Soper,Dprimloc,Sloc,PWbc,Pbc,T,W,a,panlen,tolsep,izone,nsub,np);
    relerr(k)=abs((refvals(k)-eigvec(k))./refvals(k));      
    disp(' ')
    disp('************ pure Steklov eigenvalues for square ************')
    disp('   semi-analytic:     numerical:         rel error:  mult: ')
    for n=1:k
      entry1=sprintf('%19.15f',refvals(n));
      entry2=sprintf('%19.15f',eigvec(n));
      entry3=sprintf('%12.3e',relerr(n));    
      entry4=sprintf('%5u',multvec(n));
      disp([entry1 entry2 entry3 entry4])
    end
    disp('*************************************************************')
    disp(' ')
  end

  function [myeig,mymult,mcM,lmb1]=eigsearch(mcM,lmb1,slope,Dprim,Soper, ...
		Dprimloc,Sloc,PWbc,Pbc,T,W,a,panlen,tolsep,izone,nsub,np)
  multip=zeros(5,1);
  istep=0;
  modus=0;
  if mcM(1) > tolsep
    mcM1=mcM(1);
    mcM1x=mcM(2);    
  elseif mcM(2) > tolsep
    mcM1=mcM(2);
    mcM1x=mcM(3);    
  else
    mcM1=mcM(3);
    mcM1x=mcM(4);    
  end
  while modus == 0
    lmb2=lmb1-mcM1/slope;
    mcM=geteig30(lmb2,Dprim,Soper,Dprimloc,Sloc,PWbc,Pbc,T,W,a,panlen, ...
		      izone,nsub,np);
    istep=istep+1;
    if mcM(1) > tolsep
      mcM2=mcM(1);
      mcM2x=mcM(2);          
    else
      mcM2=mcM(2);
      mcM2x=mcM(3);              
    end
    multip=[multip(2:end);mcM2/mcM1];
    c0=sum(multip)/5;
    relres=norm(multip-c0)/norm(multip);
    slope1=(mcM2-mcM1)/(lmb2-lmb1);
    slope2=(mcM2x-mcM1x)/(lmb2-lmb1);
    if mcM2 < 2e-1 && mcM2x/mcM2 > 3 && slope2/slope1 < 3
      modus=1;
    elseif relres < tolsep
      modus=1;
    else
      lmb1=lmb2;
      mcM1=mcM2;
      mcM1x=mcM2x;      
    end
  end
  disp(['  lookout_steps: ',num2str(istep)])
%   *** Secant method starts: ***
  iter=0;
  exflag=0;
  nextstop=0;
  while exflag == 0
    lmb3=lmb2-mcM2*(lmb2-lmb1)/(mcM2-mcM1);
    if lmb3==lmb2 || nextstop == 1
      exflag=1;
      if abs(mcM2) < abs(mcM1)
	lmbsol=lmb2;
      else
	lmbsol=lmb1;
      end
      myeig=lmbsol;
    elseif abs(lmb3-lmb2)/abs(lmb2) < 10*eps
      nextstop=1;
    end
    if exflag == 0
      mcM=geteig1(lmb3,Dprim,Soper,Dprimloc,Sloc,PWbc,Pbc,T,W,a, ...
		       panlen,izone,nsub,np);
      iter=iter+1;
      lmb1=lmb2;
      lmb2=lmb3;
      mcM1=mcM2;
      mcM2=mcM(1);
    end
  end
  disp(['  secant_iterations: ',num2str(iter)])
  lmb1=lmb2;
  [mcM,mymult]=geteig3(lmb1,Dprim,Soper,Dprimloc,Sloc,PWbc,Pbc,T,W,a, ...
			    panlen,izone,nsub,np);
  
  function mcM=geteig1(lmb,Dprim,Soper,Dprimloc,Sloc0,PWbc,Pbc,T,W, ...
			   a,panlen,izone,nsub,np)
  RRi=Rcomp(lmb,Dprimloc,Sloc0,PWbc,Pbc,T,W,a,panlen,izone,nsub,np);
  mcM=real(eigs(RRi+lmb*Soper+Dprim,1,'sm'));
  
  function [mcM,mymult]=geteig3(lmb,Dprim,Soper,Dprimloc,Sloc0,PWbc,Pbc, ...
				    T,W,a,panlen,izone,nsub,np)
  RRi=Rcomp(lmb,Dprimloc,Sloc0,PWbc,Pbc,T,W,a,panlen,izone,nsub,np);
  myeig=eig(RRi+lmb*Soper+Dprim);
  [~,myind]=sort(abs(myeig));
  mcM=real(myeig(myind));
  m1=mcM(1); % smallest absolute value
  mcM=mcM(2:end);
  mcM=mcM(mcM>0);
  m2=mcM(1); % smallest positive value among rest
  m3=mcM(2); % second smallest positive value among rest
  m4=mcM(3); % third smallest positive value among rest
  mcM=[m1;m2;m3;m4];
  mymult=nnz(abs(myeig)<5*eps*lmb);
  
  function mcM=geteig30(lmb,Dprim,Soper,Dprimloc,Sloc0,PWbc,Pbc,T, ...
			    W,a,panlen,izone,nsub,np)
  RRi=Rcomp(lmb,Dprimloc,Sloc0,PWbc,Pbc,T,W,a,panlen,izone,nsub,np);
  [~,myeig]=eigs(RRi+lmb*Soper+Dprim,6,'sm');
  myeig=diag(myeig);
  [~,myind]=sort(abs(myeig));
  mcM=real(myeig(myind));
  m1=mcM(1); % smallest absolute value
  mcM=mcM(2:end);
  mcM=mcM(mcM>0);
  m2=mcM(1); % smallest positive value among rest
  m3=mcM(2); % second smallest positive value among rest
  mcM=[m1;m2;m3];
  
  function RRi=Rcomp(lmb,Dprimloc,Sloc0,PWbc,Pbc,T,W,a,panlen,izone,nsub,np)
  starL=17:80;
  circL=[1:16 81:96];
  for level=1:nsub
    divi=2^(nsub-level);
    sinterdiff=panlen/divi;
    [~,awzploc]=zlocinit6(T,W,sinterdiff,a);
    Sloc=Sloc0/divi-(nsub-level)*log(2)/pi*ones(96,1)*awzploc';
    MAT=eye(96)+Dprimloc+lmb*Sloc;   
    if level==1
      R=inv(MAT(starL,starL));
    end
    R=SchurBana(PWbc,Pbc,MAT,R,starL,circL);
  end
  RRi=speye(np);
  Ri=inv(R);
  for ic=1:4
    RRi(izone(:,ic),izone(:,ic))=Ri;
  end
  
  function [z,awzp,nz,zinter,s]=zlocinit6(T,W,sinterdiff,a)
  w=[W/4;W/4;W/2]*sinterdiff;
  w=[flipud(w);w];
  s=[(T+1)/4;(T+3)/4;(T+3)/2]*sinterdiff;
  z=a*[1i*flipud(s);s];
  zp=a*[-1i*ones(48,1);ones(48,1)];
  awzp=abs(zp).*w;
  nz=-[ones(48,1);1i*ones(48,1)];
  zinter=a*[2i;1i;0.5i;0;0.5;1;2]*sinterdiff;
  s=[-flipud(s);s];
  
  function [z,awzp,nz,np,zinter]=zinit(sinter,sinterdiff,T,W,a,npan)
  np=16*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    pdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+pdif*T;
    w(myind)=W*pdif;
  end
  z=zfunc(s,a);
  zp=zpfunc(s,a);
  zinter=zfunc(sinter,a);  
  nz=-1i*zp./abs(zp);
  awzp=w.*abs(zp);

  function zout=zfunc(s,a)
  np=length(s);
  zout=zeros(np,1);
  for k=1:np
    if     s(k)<-1.5
      zout(k)=-0.5*a-(s(k)+2)*1i*a;
    elseif s(k)<-0.5
      zout(k)= (s(k)+1)*a-0.5i*a;
    elseif s(k)< 0.5
      zout(k)= 0.5*a+s(k)*1i*a;
    elseif s(k)< 1.5
      zout(k)=-(s(k)-1)*a+0.5i*a;
    else
      zout(k)=-0.5*a-(s(k)-2)*1i*a;
    end
  end

  function zpout=zpfunc(s,a)
  np=length(s);
  zpout=zeros(np,1);
  for k=1:np
    if     s(k)<-1.5
      zpout(k)=-1i*a;
    elseif s(k)<-0.5
      zpout(k)= a;
    elseif s(k)< 0.5
      zpout(k)= 1i*a;
    elseif s(k)< 1.5
      zpout(k)=-a;
    else
      zpout(k)=-1i*a;
    end
  end
  
  function A=SchurBana(PW,P,K,A,starL,circL)
  starS=17:48;
  circS=[1:16 49:64];
  VA=K(circL,starL)*A;
  PTA=PW'*A;
  PTAU=PTA*K(starL,circL);
  DVAUI=inv(K(circL,circL)-VA*K(starL,circL));
  DVAUIVAP=DVAUI*(VA*P);
  A(starS,starS)=PTA*P+PTAU*DVAUIVAP;
  A(circS,circS)=DVAUI;
  A(circS,starS)=-DVAUIVAP;
  A(starS,circS)=-PTAU*DVAUI;

  function M1=MAinit(z,nz,awzp)
% *** adjoint of double layer potential ***   
  N=length(z); 
  M1=zeros(N);
  for m=1:N
    M1(:,m)=awzp(m)*real(nz./(z(m)-z));
  end
  M1(1:N+1:N^2)=0;
  M1=M1/pi;

  function M1=MLinitC(z,nz,awzp,zinter,nseg,iper)
% *** Logarithmic potential log(|tau-z|)dt ***   
% *** iper=0,1 (0 is open arc, 1 is closed contour) ***
  N=length(z);
  Ng=16;
  M1=zeros(N);
  for m=1:N
    M1(:,m)=log(abs(z(m)-z))*awzp(m);
  end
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
    TMP=LGIcompRecFASon(z(myind),z(myind),zinter(k),zinter(k+1), ...
			nz(myind),awzp(myind));
    M1(myind,myind)=TMP.*awzp(myind,ones(1,Ng)).';
  end
% *** superdiagonal blocks (targets to the left) ***
  for k=kstart:nseg
    myinds=(k-1)*Ng+1:k*Ng;
    km1=mod(k-2,nseg)+1;
    myindt=(km1-1)*Ng+1:km1*Ng;       
    [TMP,accept]=LGIcompRecFASon(z(myindt),z(myinds),zinter(k), ...
				 zinter(k+1),nz(myinds),awzp(myinds));
    na=length(accept);
    M1(myindt(accept),myinds)=TMP.*awzp(myinds,ones(1,na)).';
  end
% *** subdiagonal blocks (targets to the right) ***
  for k=1:kend
    myinds=(k-1)*Ng+1:k*Ng;
    kp1=mod(k,nseg)+1;
    myindt=(kp1-1)*Ng+1:kp1*Ng;       
    [TMP,accept]=LGIcompRecFASon(z(myindt),z(myinds),zinter(k), ...
				 zinter(k+1),nz(myinds),awzp(myinds));
    na=length(accept);
    M1(myindt(accept),myinds)=TMP.*awzp(myinds,ones(1,na)).';
  end
  M1=M1/pi;
  
  function [LGIV,accept]=LGIcompRecFASon(ztarg,zsource,za,zb,nz,awzp)
% *** absolute values, transformed ztarg and z ***
  zmid=zb+za;
  zdif=zb-za;     
  cc=zdif/2;
  ztgtr=(2*ztarg-zmid)/zdif;
  zsctr=(2*zsource-zmid)/zdif;
  Ng=length(zsctr);
  tol=2.0;
  accept=1:Ng;
  accept=accept(abs(ztgtr)<tol);
  alen=length(accept);
  A=ones(Ng);
  for k=2:Ng
    A(:,k)=A(:,k-1).*zsctr;
  end
  p=zeros(Ng+1,1);
  Q=zeros(Ng,alen);
  c=((1-(-1).^(1:Ng))./(1:Ng))';
  for jj=1:alen
    j=accept(jj);
    upp=log(1-ztgtr(j));
    loo=log(-1-ztgtr(j));
    p(1)=upp-loo;
    p111=upp+loo;
    for k=2:Ng+1
      p(k)=ztgtr(j)*p(k-1)+c(k-1);
    end
    Q(1:2:Ng-1,jj)=(p111-p(2:2:Ng))./(1:2:Ng-1)';
    Q(2:2:Ng,jj)=(p(1)-p(3:2:Ng+1))./(2:2:Ng)';
  end
  tmp=cc*conj(nz)./awzp;
  LGIV=imag(1i*log(cc)+Q.'/A.*tmp(:,ones(1,alen)).');

  function eigenvec=mynewton2(kkup)
  eigenvec=zeros(kkup*4,1);
  icasevec=[2 4 1 3];
  for k=1:kkup
    for kk=1:4
      icase=icasevec(kk);
      if k==1 && kk==2
	eigenvalue=1;
      else
	xk=myasymp(k,icase);
	dxk=xk;
	iter=0;
	while abs(dxk/xk)>eps && iter<9
	  dxk=-f(xk,icase)/fprim(xk,icase);
	  xk=xk+dxk;
	  iter=iter+1;
	end
	if icase==1 || icase==2
	  eigenvalue=xk*tanh(xk);
	elseif icase==3 || icase==4
	  eigenvalue=xk*coth(xk);
	end
      end
      eigenvec((k-1)*4+kk)=eigenvalue;
    end
  end
  
  function fout=myasymp(k,icase)
  if icase==1 || icase==3
    fout=3*pi/4+(k-1)*pi;
  elseif icase==2 || icase==4
    fout=pi/4+(k-1)*pi;
  end
    
  function fout=f(x,icase)
  if icase==1
    fout=tan(x)+tanh(x);    
  elseif icase==2
    fout=tan(x)-coth(x);
  elseif icase==3
    fout=tan(x)+coth(x);
  elseif icase==4
    fout=tan(x)-tanh(x);    
  end
  
  function fpout=fprim(x,icase)
  if icase==1
    fpout=sec(x)^2+sech(x)^2;
  elseif icase==2
    fpout=sec(x)^2+csch(x)^2;
  elseif icase==3
    fpout=sec(x)^2-csch(x)^2;  
  elseif icase==4
    fpout=sec(x)^2-sech(x)^2;
  end
    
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
  