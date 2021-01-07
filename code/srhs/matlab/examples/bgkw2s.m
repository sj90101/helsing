  function bgkw2s
% **********************************************************************************
% * Solve the BGKW equation using the RCIP method
% *    
% * This function solves the so-called BGKW equation  
% *    
% *    u(x)-\frac{1}{k\sqrt{\pi}} \int_0^1 J_{-1}\left(\frac{|x-y|}{k}\right) u(y)dy
% *    =f(x), where
% *    
% *    f(x) = \frac{1}{2\sqrt{\pi}}\left( J_0\left(\frac{1-x}{k}\right)
% *                                      -J_0\left(\frac{x}{k}\right) \right), 
% *    
% *    J_0, J_{-1} are the Abramowitz functions.
% *    
% * The RCIP method is based on simple14.m by Johan.
% * The initializer is removed since there is no scaling invariance.    
% *    
% *    
% * In the same flavor as bgkw2j.m by Johan. But each panel can  
% * be upsampled (or divided) by an arbitrary interger factor.
% * Dyadic refinement toward end points.
% * 
% * Abramowitz function evaluators are improved.
% * 
% *    
% * Last changed 2021-01-07 by Shidong Jiang 
% *********************************************************************************
  close all
  format long
  format compact
  set(0,'DefaultAxesFontSize',12)
% *** User specified quantities ***************************************************
% table3 from Jiang and Luo JCP 2016 p. 416-434
  table3=[0.003   -1.490909702131201e-3   1.242445655299172e-1; ...
          0.01    -4.900405009657547e-3   1.225330275292623e-1; ...
          0.03    -1.413798601526842e-2   1.180147037188893e-1; ...
          0.1     -4.155607782558620e-2   1.057028408172292e-1; ...
	      0.3     -9.344983511356682e-2   8.560111699820618e-2; ...
	      1.0     -1.694625753368226e-1   5.804708735555459e-2; ...
	      2.0     -2.083322536749375e-1   4.281659776113917e-2; ...
	      3.0     -2.266437497658084e-1   3.489298506190833e-2; ...
	      5.0     -2.446632678455994e-1   2.627042060967383e-2; ...
	      7.0     -2.536943539674479e-1   2.147460412330841e-2; ...
	      10.0    -2.611624603488405e-1   1.714449048590649e-2; ...
	      30.0    -2.743853873277227e-1   8.043009085700258e-3; ...
	      100.0   -2.796682147138912e-1   3.226757181742400e-3];
  kval=table3(:,1); % values of the Knudsen number
  pref=table3(:,2); % values of the stress P_{xy}
  qref=table3(:,3); % values of the half-channel mass flow rate Q = \int_{1/2}^1 rho(x)dx

% ****************************************************
  T16=Tinit16;
  W16=Winit16;
  Ng=16;
%
% *** Pbc and PWbc prolongation matrices ***
  [IP,IPW]=IPinit(T16,W16);
  Pbc  = IP;
  PWbc = IPW;
  PbcL = blkdiag(Pbc,eye(16));
  
  starS=1:16;
  starL=1:32;
  circL=33:48;

  sidiloc=[0.5;0.5;1];
  LogCloc=LogCinit(sidiloc,T16,W16,3,48,0);  
%
  nsub=40;
  nplot=length(kval);
  kstart = 1;
  qval=zeros(nplot-kstart+1,1);
  qref=qref(kstart:end);
  
  for k=kstart:nplot
    lambda=kval(k); % Knudsen number

    if lambda>0.1
      npan0=8;  % number of coarse panels
    else
      npan0=16;
    end
    
    hmax=1.5*lambda;
    
    if lambda >=1/npan0
      nsub0=0;
    else
      h0=1/npan0;
      nsub0=ceil(log2(h0/hmax));
    end
    
    disp(['Knudsen number = ',num2str(lambda)])
% *** Panels, discretization points, and weights ***
    [sinter,sinterdiff,npan]=panelinit(nsub0,npan0);
    disp(['npan = ', num2str(npan)])    
    [z,w,np]=zinit(sinter,sinterdiff,T16,W16,npan);
    AbsC=AbsCinit(T16,W16);

    t1=cputime;
    LogC=LogCinit(sinterdiff,T16,W16,npan,np,0);
    Kcirc=MAinit(LogC,AbsC,lambda,z,w,sinterdiff,np);    
    dt=cputime-t1;
    disp(['Coarse matrix construction time = ', num2str(dt), ' seconds'])
    
    if nsub0 >= 1
      
      hmin=sinterdiff(1);
      npanfin=round(1/hmin);
      sinterfin=linspace(0,1,npanfin+1)';
      sinterdifffin=ones(npanfin,1)/npanfin;
    
      [zfin,wfin,npfin]=zinit(sinterfin,sinterdifffin,T16,W16,npanfin);
      disp(['npanfin = ', num2str(npanfin)])    
    
      t1=cputime;
      LogCfin=LogCinit(sinterdifffin,T16,W16,npanfin,npfin,0);
      
%      Mfin=MAinit(LogCfin,AbsC,lambda,zfin,wfin,sinterdifffin,npfin);
      
      ndiv=ones(npan,1);
      
      for j=[3:nsub0+1 npan-nsub0:npan-2]
	if j<=nsub0+1
	  ndiv(j)=2^(j-2);
	else
	  ndiv(j)=2^(npan-j-1);
	end
      end

      for j=nsub0+2:npan-nsub0-1
	ndiv(j)=2^nsub0;
      end
      
      jfstartind=zeros(npan,1);
      for j=2:npan
	jfstartind(j)=jfstartind(j-1)+ndiv(j-1)*Ng;
      end
      
      for j=3:npan-2
        myind1a=(j-1)*16+(1:16);
	myindfa=jfstartind(j)+1:jfstartind(j+1);
	Q=Qoper(Ng,T16,ndiv(j));
	
	fcol1=jfstartind(j-1)+1;
	fcol2=jfstartind(j+2);
	
	frow1=jfstartind(j)+1;
	frow2=jfstartind(j+1);
	
	npanloc=ndiv(j-1:j+1);
	zs=zfin(fcol1:fcol2);
	ws=wfin(fcol1:fcol2);
	zt=zfin(frow1:frow2);
	LogCfinloc=LogCfin(frow1:frow2,fcol1:fcol2);
	sinterdifffinloc=sinterdifffin(sum(ndiv(1:j-2))+1:sum(ndiv(1:j+1)));
% construct fine matrix blocks corresponding to (j, j-1:j+1) blocks
% on the coarse grid	 
	Mfin=Mfinblocks(LogCfinloc,AbsC,lambda,zs,ws,sinterdifffinloc,zt,npanloc);

        for kk=-1:1
          myind1b=(kk+j-1)*16+(1:16);
	  myindfb=(jfstartind(j+kk)+1:jfstartind(j+kk+1))-jfstartind(j-1);
%	  myindfb=jfstartind(j+kk)+1:jfstartind(j+kk+1);
	  P=IPinitloc(T16,W16,ndiv(j+kk));
          Kcirc(myind1a,myind1b)=Q*Mfin(:,myindfb)*P;
%          Kcirc(myind1a,myind1b)=Q*Mfin(myindfa,myindfb)*P;
        end
      end
      dt=cputime-t1;
      disp(['Fine matrix construction time = ', num2str(dt), ' seconds'])
    end

    starind1=1:32; % left end point at 0
    starind2=np-31:np; % right end point at 1
%
% *** The K_coa^\circ matrix is set up ***
    Kcirc(starind1,starind1)=zeros(32);
    Kcirc(starind2,starind2)=zeros(32);
%
    fcoa=f(z,lambda); % the singular right-hand side
    
    fcirccoa=fcoa;
    fcirccoa(starind1)=0;
    fcirccoa(starind2)=0;
%
%
% *** Recursion for the R matrix ***
    R=speye(np);
    npanf=npan;
    if nsub0>=1
      npanf=npanfin;
    end
    [R(starind1,starind1),rf,Rstor,rfstor,Kstor,fibstor]=Rcomp(LogCloc,AbsC, ...
		lambda,T16,W16,Pbc,PWbc,starS,starL,circL,nsub,npanf);
    
% R matrix at the right end point by symmetry
    R(starind2,starind2)=rot90(R(starind1,starind1),2);
%
% *** Solving main linear system for vtilde ***
    rfstarcoa1=rf; % singular part at the left end point
    rfstarcoa2=-rot90(rf,2); % singular part at the right end point by symmetry
    
    rhs=fcirccoa-Kcirc(:,starind1)*rfstarcoa1-Kcirc(:,starind2)*rfstarcoa2;

    t1=cputime;
    [vtilde,it]=myGMRESR(Kcirc,R,rhs,np,400,eps);
    dt=cputime-t1;
    disp(['Time on GMRES = ', num2str(dt), ' seconds'])

    disp(['GMRES iter = ',num2str(it)])
    disp ' '
%
% *** Post processing ***
    rhohat=R*vtilde;
    rhohat(starind1)=rhohat(starind1)+rfstarcoa1;
    rhohat(starind2)=rhohat(starind2)+rfstarcoa2;
    
%    figure
%    plot(z,rhohat)
%    pause
% evaluate the half-channel mass flow rate
% by rhohat. npan must be even for this to be accurate.    
    qval(k-kstart+1)=w(np/2+1:end)'*rhohat(np/2+1:end);
  end

  format long e
  disp('     Q value (2016)            Q value (now)')  
  disp([qref qval]);
  rerr=norm((qref-qval)./qref, Inf);
  disp ' '
  disp(['maximum relative error in Q value = ',num2str(rerr)])
  

  function fout=f(z,lambda)
% the right hand side    
  fout=(abram0((1-z)/lambda)-abram0(z/lambda))/(2*sqrt(pi));

  function [R,rf,Rstor,rfstor,Kstor,fibstor]=Rcomp(LogC,AbsC,lambda, ...
			T16,W16,Pbc,PWbc,starS,starL,circL,nsub,npan)
  Rstor=zeros(32,32,nsub);
  rfstor=zeros(32,nsub);
  Kstor=zeros(48,48,nsub);
  fibstor=zeros(48,nsub);
  for level=1:nsub
    [z,w,sidi]=zlocinit(T16,W16,nsub,level,npan);
    floc=f(z,lambda);

    K=MAinit(LogC,AbsC,lambda,z,w,sidi,48);
    MAT=eye(48)+K;
    K(starL,starL)=zeros(32);
    if level==1
      R=inv(MAT(starL,starL));
      rf=R*floc(starL);
    end
    Rstor(:,:,level)=R;  
    rfstor(:,level)=rf;
    Kstor(:,:,level)=K;  
    fibstor(:,level)=floc;
    rf=SchurBanarf(PWbc,MAT,R,rf,floc,starS,starL,circL);
    R=SchurBana(Pbc,PWbc,MAT,R,starS,starL,circL);
  end

  function A=SchurBana(P,PW,K,A,starS,starL,circL)
  circS=17:32;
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
  circS=17:32;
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

  function M1=MAinit(LogC,AbsC,lambda,z,w,sinterdiff,N)
% *** the kernel K(x,y)=J_{-1}(|x-y|/lambda) ***   
  M1=zeros(N);
%  MA=zeros(N); % absolute value part
%  ML=zeros(N); % log part
  W=w(:,ones(1,N))';
  zdiff=abs(z-z.')/lambda;
  M1=abramm1(zdiff).*W;
  
%  for m=1:N
%    M1(:,m)=w(m)*abramm1(abs(z-z(m))/lambda);
%    [~,MA(:,m),ML(:,m)]=jm1parts(abs(z-z(m))/lambda);
%  end

  [MS0, ~, ML0]=jm1parts(0);
  
% fix the logarithimic singularity  
  myind=find(LogC);
%  M1(myind)=M1(myind)+ML(myind).*LogC(myind).*W(myind);
  ML=jm1log(zdiff(myind));
  M1(myind)=M1(myind)+ML.*LogC(myind).*W(myind);
  for m=1:N
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    M1(m,m)=( MS0 + ML0*(LogC(m,m)+log(dsd)-log(lambda)) )*w(m);
  end

% fix the absolute value singularity, only diagonal blocks 
  npan = N/16;

  for k=1:npan
    ind=(k-1)*16+1:k*16;
    MA=jm1abs(abs(z(ind)-z(ind).')/lambda);
    scale=sinterdiff(k)/2/lambda;
%    M1(ind,ind)= M1(ind,ind)+scale*MA(ind,ind).*AbsC.*W(ind,ind);
    M1(ind,ind)= M1(ind,ind)+scale*MA.*AbsC.*W(ind,ind);
  end    

  M1=-M1/(lambda*sqrt(pi));
  
  function M1=Mfinblocks(LogC,AbsC,lambda,zs,ws,sinterdiff,zt,npan)
% *** the kernel K(x,y)=J_{-1}(|x-y|/lambda) ***
  ns=length(zs);
  nt=length(zt);
  M1=zeros(nt,ns);
%  MS=zeros(nt,ns); % smooth part
%  MA=zeros(nt,nt); % absolute value part
%  ML=zeros(nt,ns); % log part
  W=ws(:,ones(1,nt))';
  zdiff=abs(zt-zs.')/lambda;
  
  M1=abramm1(zdiff).*W;
%  for m=1:ns
%    M1(:,m)=ws(m)*abramm1(abs(zt-zs(m))/lambda);
%    [~,MA(:,m),ML(:,m)]=jm1parts(abs(zt-zs(m))/lambda);
%  end

  [MS0, ~, ML0]=jm1parts(0);
  
% fix the logarithimic singularity
  
  myind=find(LogC);
%  ML(myind)=jm1log(zdiff(myind));
  ML=jm1log(zdiff(myind));
  
  M1(myind)=M1(myind)+ML.*LogC(myind).*W(myind);
%  ML=zeros(16,48);
%  for m=1:npan(2)
%    ind1=(m-1)*16+(1:16);
%    ind2=npan(1)*16+(m-2)*16+(1:48);
%    zt1=zt(ind1);
%    zs1=zs(ind2);
%    z=abs(zt1-zs1.')/lambda;
%    ML=jm1log(z);
%    M1(ind1,ind2)=M1(ind1,ind2)+ML.*LogC(ind1,ind2).*W(ind1,ind2);
%  end
    
  for m=npan(1)*16+(1:npan(2)*16)
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    mt=m-npan(1)*16;
    M1(mt,m)=( MS0 + ML0*(LogC(mt,m)+log(dsd)-log(lambda)) )*ws(m);
  end

% fix the absolute value singularity, only diagonal blocks
  MA=zeros(16);
  for k=npan(1)+(1:npan(2))
    ind=(k-1)*16+1:k*16;
    ind1=ind-npan(1)*16;
    zloc=zt(ind1);
    z=abs(zloc-zloc.')/lambda;
    MA=jm1abs(z);
    scale=sinterdiff(k)/2/lambda;
    M1(ind1,ind)= M1(ind1,ind)+scale*MA.*AbsC.*W(ind1,ind);
  end    

  M1=-M1/(lambda*sqrt(pi));
  clear W
  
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
  
  function [z,w,np,s]=zinit(sinter,sinterdiff,T,W,npan)
  np=16*npan;
  s=zeros(np,1);
  w=zeros(np,1);
  for k=1:npan
    myind=(k-1)*16+1:k*16;
    sdif=sinterdiff(k)/2;
    s(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=W*sdif;
  end
  z=zfunc(s) ;

  function [z,w,sidi]=zlocinit(T,W,nsub,level,npan)
  denom=2^(nsub-level)*npan;
  s=[T/4+0.25;T/4+0.75;T/2+1.5]/denom;
  w=[W/4;W/4;W/2]/denom;
  sidi=[0.5;0.5;1]/denom;  
  z=zfunc(s);
  
  function zout=zfunc(s)
  zout=s;

  function M1=AbsCinit(T,W)
% *** Corrections to absolute singularity |x-y| ***   
  M1=zeros(16);
  A=ones(16);
  for k=2:16
    A(:,k)=T.*A(:,k-1);
  end

  fint=zeros(16);
% fint(i,j)=\int_{-1}^1 |T_i-y| y^{j-1}dy
  for j=1:16
    fint(:,j)=2/(j*(j+1))*T.^(j+1)+(1-(-1)^j)/(j+1)-(1+(-1)^j)*T/j;
  end
  M1=fint/A;
  TMP=-abs(T-T');
  M1=TMP+M1./W(:,ones(1,16))';
  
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
  TMP=-log(abs(T-T'));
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
  %[~,~,U,~]=legeexps(16);
  %IP=legepols(T2,15)*U;
  
  IPW=IP.*(W2*(1./W)');

  
  function [Ploc,PWloc]=IPinitloc(T,W,ndiv)
% P is 16 ndiv x 16 matrix that interpolates data at 16 Legendre nodes
% on [-1,1] to 16 ndiv composite Legendre nodes (i.e., divide [-1,1]
% into ndiv equal panels and assign 16 Legendre nodes on each panel)
%
% PW is its left inverse.
%
  A=ones(16);
  AA=ones(16*ndiv,16);
  T2=zeros(16*ndiv,1);
  h=2/ndiv;
  for i=1:ndiv
    T2((i-1)*16+1:i*16)=-1+(i-1)*h+(T+1)/2*h;
  end
  
  W2=repmat(W,ndiv,1)/ndiv;
  for k=2:16
    A(:,k)=A(:,k-1).*T;
    AA(:,k)=AA(:,k-1).*T2;   
  end
  Ploc=AA/A;

  % the following two lines use Legendre expansion coefficients 
  % to compute Ploc   
%  [~,~,U,~]=legeexps(16);
%  Ploc=legepols(T2,15)*U;
  
%  PWloc=Ploc.*(W2*(1./W)'); % use PW as Q
  PWloc=Qoper(16,T,ndiv); % use Q in Qoper as Q

  PWloc=PWloc';

  % both PW and Q are the left inverse of P, but they differ
  % from each other significantly. However, the effect seems
  % to be indistinguishable.
%   norm(PWloc-PWloc1)/norm(PWloc1)
%   norm(PWloc1'*Ploc-eye(16))
%   norm(PWloc'*Ploc-eye(16))
  
  function IQQ=Qoper(N,T,ndiv)
% Divide [-1,1] into ndiv panels and evaluate function at N x ndiv 
% Legendre nodes. Q interpolates these function values back to N
% Legendre nodes on [-1,1].
% Q is N x N ndiv matrix.
% Q P = I
  if ndiv==1
    IQQ=eye(N);
  else
    T1=(T+1)/2;
    %[~,~,U,~]=legeexps(16);
    IQQ=zeros(N,N*ndiv);
    h=1/ndiv;
    mysum=0;
    for idiv=1:ndiv
      Tnow=T1(T1>(idiv-1)*h & T1<=idiv*h);
      n=length(Tnow);
      if n>0
        TShort=(Tnow-(idiv-1)*h)/h*2-1;
        A=ones(N);
        AS=ones(n,N);
        for k=1:N-1
            A(:,k+1)=A(:,k).*T;
            AS(:,k+1)=AS(:,k).*TShort;
        end
        IQQ(mysum+1:mysum+n,(idiv-1)*N+1:idiv*N)=AS/A;
        % use Legendre expansion coefficients instead to calculate Q
        % IQQ(mysum+1:mysum+n,(idiv-1)*N+1:idiv*N)=legepols(TShort,15)*U;
        mysum=mysum+n;
      end
    end
  end
  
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  functions for evaluating the Abramowitz functions
%   
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  function v = abram0(x)
% evaluate the Abramowitz function of order zero J_0(x), 
% translation of the Fortran code by McLeod 

% separates the logarithmic part when x is small

  ab0f = [-0.68121927093549469816d0, -0.78867919816149252495d0, ...
	       0.5121581776818819543d-1, -0.71092352894541296d-3, ...
	       0.368681808504287d-5, -0.917832337237d-8, 0.1270202563d-10, ...
	      -0.1076888d-13, 0.599d-17];

  ab0g = [-0.60506039430868273190d0, -0.41950398163201779803d0, ...
           0.1703265125190370333d-1, -0.16938917842491397d-3, ...
	       0.67638089519710d-6, -0.135723636255d-8, ...
	       0.156297065d-11, -0.112887d-14, 0.55d-18];
  
  ab0h = [1.38202655230574989705d0, -0.30097929073974904355d0, ...
	      0.794288809364887241d-2, -0.6431910276847563d-4, ...
	      0.22549830684374d-6, -0.41220966195d-9, ...
	      0.44185282d-12, -0.30123d-15, 0.14d-18];
  
  ab0as = [1.97755499723693067407d+0, -0.1046024792004819485d-1, ...
	       0.69680790253625366d-3, -0.5898298299996599d-4, 0.577164455305320d-5, ...
	      -0.61523013365756d-6, 0.6785396884767d-7, -0.723062537907d-8, ...
	       0.63306627365d-9, -0.989453793d-11, -0.1681980530d-10, 0.673799551d-11,...
	      -0.200997939d-11, 0.54055903d-12, -0.13816679d-12, 0.3422205d-13, ...
	      -0.826686d-14, 0.194566d-14, -0.44268d-15, 0.9562d-16, -0.1883d-16, ...
	       0.301d-17, -0.19d-18, -0.14d-18, 0.11d-18, -0.4d-19, 0.2d-19, -0.1d-19];

  gval0 = 0.13417650264770070909D+00;

  lnxmin = -708.3964D+00;
  nterma = 22;
  ntermf = 8;
  ntermg = 8;
  ntermh = 8;
  onerpi = 0.56418958354775628695D+00;
  rt3bpi = 0.97720502380583984317D+00;
  rtpib2 = 0.88622692545275801365D+00;
 
  xlow1 = 1.490116D-08;
 
  v=zeros(size(x));
  
  if sum(x<0)>0
    error('Abram0 - Fatal error: argument x<0');
  end

  v(x==0)=rtpib2;
  
  ind=find(x~=0 & x<xlow1);
  if ~isempty(ind)
    v(ind)=rtpib2+x(ind).*(log(x(ind))-gval0);
  end
  
  ind=find(x>=xlow1 & x<=2);
  if ~isempty(ind)
    t=x(ind).*x(ind)/2-1;
    fval=mycheval(ntermf,ab0f,t);
    gval=mycheval(ntermg,ab0g,t);
    hval=mycheval(ntermh,ab0h,t);
    v(ind)=fval/onerpi+x(ind).*(log(x(ind)).*hval-gval);
  end
  
  ind=find(x>2);
  if ~isempty(ind)
    nu=3*(x(ind)/2).^(2/3);
    t=6./nu-1;
    asval=mycheval(nterma,ab0as,t);
    asln=log(asval/rt3bpi)-nu;
    ind2=find(asln>=lnxmin);
    u=zeros(size(asln));
    u(ind2)=exp(asln(ind2));
    v(ind)=u;
  end
%
%
%
  function f=cheval (n, a, t)
%
% converted to matlab code by Shidong Jiang
% *****************************************************************************80
% 
%  CHEVAL evaluates a Chebyshev series.
% 
%   Discussion:
% 
%     This function evaluates a Chebyshev series, using the
%     Clenshaw method with Reinsch modification, as analysed
%     in the paper by Oliver.
% 
%   Modified:
% 
%     07 August 2004
% 
%   Author:
% 
%     Allan McLeod,
%     Department of Mathematics and Statistics,
%     Paisley University, High Street, Paisley, Scotland, PA12BE
%     macl_ms0@paisley.ac.uk
% 
%   Reference:
% 
%     Allan McLeod,
%     Algorithm 757, MISCFUN: A software package to compute uncommon
%       special functions,
%     ACM Transactions on Mathematical Software,
%     Volume 22, Number 3, September 1996, pages 288-301.
% 
%     J Oliver,
%     An error analysis of the modified Clenshaw method for
%     evaluating Chebyshev and Fourier series,
%     Journal of the IMA,
%     Volume 20, 1977, pages 379-391.
% 
%   Parameters:
% 
%     Input, integer N, the number of terms in the sequence.
% 
%     Input, real ( kind = 8 ) A(0:N), the coefficients of the Chebyshev series.
% 
%     Input, real ( kind = 8 ) T, the value at which the series is
%     to be evaluated.
% 
%     Output, real ( kind = 8 ) CHEVAL, the value of the Chebyshev series at T.
% 
  test=0.6;
  f=zeros(size(t));
%
%  T <= -0.6, Reinsch modification.
%
  ind1=find(t<= -test);
  
  if ~isempty(ind1)

    tt = 2*(t(ind1) + 1);
    d1 = zeros(size(tt));
    u2 = d1;
    u1=u2;

    for i = n+1:-1:1
      d2 = d1;
      u2 = u1;
      d1 = tt .* u2 + a(i) - d2;
      u1 = d1 - u2;
    end

    f(ind1) = ( d1 - d2 ) / 2;
  end
%
%  -0.6 < T < 0.6, Standard Clenshaw method.
%
  ind2=find(t<test & t>-test);
  if ~isempty(ind2)
    tt=2*t(ind2);
    u0=zeros(size(tt));
    u1=u0;
    for i = n+1:-1:1
      u2 = u1;
      u1 = u0;
      u0 = tt .* u1 + a(i) - u2;
    end

    f(ind2) = ( u0 - u2 ) / 2;
  end
%
%  0.6 <= T, Reinsch modification.
%
  ind3=find(t>=test);
  tt=2*(t(ind3)-1);
  d1=zeros(size(tt));
  u1=d1;
  for i=n+1:-1:1
    d2 = d1;
    u2 = u1;
    d1 = tt .* u2 + a(i) + d2;
    u1 = d1 + u2;
  end
  f(ind3)=(d1+d2)/2;
%
%
%
  function v = abramm1(x)
% evaluate the Abramowitz function of order -1, i.e., J_{-1}(x)

% separates the logarithmic part when x is small
  ab1f = [2.75346252702036897508d0, 1.17610413069738392519d0, ...
         -0.19639099455284834299d0, 0.420673534623196094d-2, ...
         -2.931128276017385d-5, 9.147868644539d-8, -1.5212297075d-10, ...
          1.5057254d-13, -9.583d-17, 0.4d-19];
  
  ab1g = [3.53086353828129755490d0, 0.82329331929509808437d0, ...
         -0.7519849301184628377d-1, 1.11061015913031497d-3, ...
         -5.83482250238376d-6, 1.447991062147d-8, ...
         -1.984517471d-11, 1.661439d-14, -9.13d-18];
  
  ab0h = [1.38202655230574989705d0, -0.30097929073974904355d0, ...
          0.794288809364887241d-2, -0.6431910276847563d-4, ...
          0.22549830684374d-6, -0.41220966195d-9, ...
          0.44185282d-12, -0.30123d-15, 0.14d-18];
  
  ab2h = [0.30117225010910488881d0, -0.1588667818317623783d-1, ...
          0.19295936935584526d-3, -0.90199587849300d-6, ...
          0.206105041837d-8, -0.265111806d-11, ...
          0.210864d-14, -0.111d-17];
  
  ab0as = [1.97755499723693067407d+0, -0.1046024792004819485d-1, ...
           0.69680790253625366d-3, -0.5898298299996599d-4, 0.577164455305320d-5, ...
          -0.61523013365756d-6, 0.6785396884767d-7, -0.723062537907d-8, ...
           0.63306627365d-9, -0.989453793d-11, -0.1681980530d-10, ...
           0.673799551d-11, -0.200997939d-11, 0.54055903d-12, ...
          -0.13816679d-12, 0.3422205d-13, -0.826686d-14, 0.194566d-14, ...
          -0.44268d-15, 0.9562d-16, -0.1883d-16, 0.301d-17, -0.19d-18, ...
          -0.14d-18, 0.11d-18, -0.4d-19, 0.2d-19, -0.1d-19]';
     
  ab2as = [2.46492325304334856893d0, 0.23142797422248905432d0, ...
          -0.94068173010085773d-3, 0.8290270038089733d-4, -0.883894704245866d-5, ...
           0.106638543567985d-5, -0.13991128538529d-6, 0.1939793208445d-7, ...
          -0.277049938375d-8, 0.39590687186d-9, -0.5408354342d-10, 0.635546076d-11, ...
          -0.38461613d-12, -0.11696067d-12, 0.6896671d-13, -0.2503113d-13, ...
           0.785586d-14, -0.230334d-14, 0.64914d-15, -0.17797d-15, 0.4766d-16, ...
          -0.1246d-16, 0.316d-17, -0.77d-18, 0.18d-18, -0.4d-19, 0.1d-19]';

  ab0as(1) = ab0as(1)/2;
  ab2as(1) = ab2as(1)/2;
  
  gval0 = 0.86582349735229929091d0;
  gamma = 0.57721566490153286060651d0;
  
  lnxmin = -708.3964D+00;
  nterma0 = 27;
  nterma2 = 26;
  ntermf = 9;
  ntermg = 8;
  ntermh0 = 8;
  ntermh2 = 7;
  
  onerpi = 0.56418958354775628695D+00;
  pi2 = 1.77245385090551602729816748334d0;
  rt3bpi = 0.97720502380583984317D+00;
  xlow = 2.22045d-16;
  xlow1 = 1.490116d-4;
 
  a=[-2.0000000000000000000000000000000000000000000000000D0; ...
     +1.0000000000000000000000000000000000000000000000000D0; ...
     -4.1666666666666666666666666666666666666666666666667D-2; ...
     +4.6296296296296296296296296296296296296296296296296D-4; ...
     -2.0667989417989417989417989417989417989417989417989D-6; ...
     +4.5928865373309817754262198706643151087595532039976D-9; ...
     -5.7990991632966941608916917558892867534842843484819D-12; ...
     +4.5518831737022717118459118963024228834256549046169D-15; ...
     -2.3707724863032665165864124459908452517841952628213D-18];

  b=[-1.7316469947045985818195362702472072931264780078198D0; ...
     +3.5449077018110320545963349666822903655950989122448D0; ...
     -1.1341765026477007090902318648763963534367609960901D0; ...
     -3.9387863353455911717737055185358781839945543469386D-1; ...
     +8.1979576499209751767648549925405403615420597059310D-2; ...
     +7.8775726706911823435474110370717563679891086938773D-3; ...
     -1.1577977635714663776652308016403069537515868809059D-3; ...
     -5.3588929732593077166989190728379295020334072747464D-5; ...
     +5.9806967430793448927326299487438117502610053026081D-6; ...
     +1.6539793127343542335490490965549165129732738502304D-7; ...
     -1.4719335240679294091760668290304035256638539447040D-8; ...
     -2.7338501036931474934695026389337463024351633888106D-10; ...
     +2.0078726603525024874472946222860416356501683654204D-11; ...
     +2.6961046387506385537174582238005387597979915077027D-13; ...
     -1.6760795833721868880525746902531471557190633459574D-14; ...
     -1.7118124690480244785507671262225642919352327033033D-16; ...
     +9.1839792232715994576195555638833867759620923522355D-18];


  a = a/2;
  b = b/2;

  v=zeros(size(x));
  
  if sum(x<0)>0
    error('Abram - Fatal error: argument x<0');
  end

  v(x==0)=0; % fake value, should blow up when x is equal to 0
  
  ind=find(x~=0 & x<xlow);
  if ~isempty(ind)
  v(ind)=-log(x(ind))-gval0;
  end

  ind=find(x>=xlow & x<xlow1);
  if ~isempty(ind)
    x2=x(ind).^2;
    x4=x2.^2;
    x6=x2.*x4;
    x8=x4.*x4;    

    feven=b(1)+b(3)*x2+b(5)*x4+b(7)*x6+b(9)*x8;
    fodd=b(2)+b(4)*x2+b(6)*x4+b(8)*x6;
    
    
    v(ind)=log(x(ind)).*(-1+x2/2-x4/48+a(4)*x6+a(5)*x8)+feven+x(ind).*fodd;
  end
  
  ind=find(x>=xlow1 & x<=2);
  if ~isempty(ind)
    [feven,fodd,flog] =jm1parts(x(ind));
    v(ind) = flog.*log(x(ind))+feven+x(ind).*fodd;
%     t=x(ind).*x(ind)/2-1;    
%     fval=cheval(ntermf,ab1f,t);
%     gval=cheval(ntermg,ab1g,t);
%     h0val=cheval(ntermh0,ab0h,t);
%     h2val=cheval(ntermh2,ab2h,t);
%     v(ind)=fval/onerpi./x(ind)-gval+log(x(ind)).*(2*x(ind).*x(ind).*h2val-h0val);
  end
  
  ind=find(x>2);
  if ~isempty(ind)
    nu=3*(x(ind)/2).^(2/3);
    t=6./nu-1;
    pols=chebpols(t,nterma0);
    as0val=pols*ab0as; %mycheval(nterma0,ab0as,t);
    as2val=pols(:,1:end-1)*ab2as; %mycheval(nterma2,ab2as,t);
    asln=log((as2val.*nu*2/3-as0val)/rt3bpi./x(ind))-nu;
    ind2=find(asln>=lnxmin);
    u=zeros(size(asln));
    u(ind2)=exp(asln(ind2));
    v(ind)=u;
  end
%
%
%
  function [feven,fodd,flog] =jm1parts(x)
% use quadruple precision fortran code to generate
% Chebyshev expansion coefficients of 
% odd, even, and log parts of J_{-1}(x) for x \in [0,10]
%
% That is, J_{-1}(x) = feven + fodd * |x| + flog * log(x)
%
% Evaluation of J_{-1}(x) by this kernel splitting gradually
% loses precision as x increases due to cancellation, even
% though in quadruple precision it is accurate to double precision.
%
% Using double precision arithmetic, the precision is only
% 1e-11 for x>7.
%
% by Shidong Jiang 
%
  ceven0 = [0.9339121500154000E+01;  0.9467951631766124E+01; ...
	        -.6909142551630843E+01;  -.4887443926742919E+01; ...
	        0.1187511775377600E+01;  -.9348289247701976E-01; ...
	        0.3627591153380088E-02;  -.8180961654295485E-04; ...
	        0.1178872899827834E-05;  -.1156887976958917E-07; ...
	        0.8100517403852717E-10;  -.4194838224358275E-12; ...
	        0.1653254193882329E-14;  -.5076725423076273E-17; ...
	        0.1238733627437446E-19];

  codd0 = [0.2762625360277227E+00;  0.3936070023845599E+00; ...
           0.1418765951993083E+01;  -.4271154385223360E+00; ...
	       0.4189464696930939E-01;  -.1968910398647824E-02; ...
	       0.5248267880174669E-04;  -.8767988412756958E-06; ...
	       0.9823332711469947E-08;  -.7755067024809453E-10; ...
	       0.4481315148667998E-12;  -.1953791457550506E-14; ...
	       0.6588109029923584E-17;  -.1753990524488704E-19];

  clog0 = [-.5001323317427930E+01;  -.7493821150778837E+01; ...
	       -.5102067942811160E+00;  0.2508222355964408E+01; ...
	       -.4427800206422171E+00;  0.3019820668279420E-01; ...
	       -.1067673263388026E-02;  0.2247303511677814E-04; ...
	       -.3065868576163888E-06;  0.2875538347259317E-08; ...
	       -.1937394988871976E-10;  0.9702899915931817E-13; ...
	       -.3712968268530488E-15;  0.1110500759672965E-17; ...
	       -.2625105260334293E-20];

  ceven = [-.22397549739050680E+01,  -.10903547112529086E+01,  0.27496747505675926E+00, ...
	       -.85177681970242364E-02,  0.91064996498192417E-04,  -.45579218424363249E-06, ...
	       0.12552838386778310E-08,  -.21080358737416782E-11,  0.23192015271928631E-14, ...
	       -.17629276801480755E-17];

  codd = [0.10750318699936001E+01,  -.66800040290638698E+00,  0.29011079027915632E-01, ...
	      -.40793040280787984E-03,  0.25600145903766450E-05,  -.85432428359255501E-08, ...
	      0.16950577917213586E-10,  -.21609709557978221E-13,  0.18745307288263214E-16, ...
	      -.11562378883729142E-19];

  clog = [0.53589797767630130E+00,  0.13870676090325767E+01,  -.14535291623992734E+00, ...
	      0.34456861250318113E-02,  -.31623343791185006E-04,  0.14257134284355958E-06, ...
	      -.36305784340104775E-09,  0.57299753365072707E-12,  -.59902812611421826E-15, ...
	      0.43613515678713152E-18];


  a=[-2.0000000000000000000000000000000000000000000000000D0; ...
     +1.0000000000000000000000000000000000000000000000000D0; ...
     -4.1666666666666666666666666666666666666666666666667D-2; ...
     +4.6296296296296296296296296296296296296296296296296D-4; ...
     -2.0667989417989417989417989417989417989417989417989D-6; ...
     +4.5928865373309817754262198706643151087595532039976D-9; ...
     -5.7990991632966941608916917558892867534842843484819D-12; ...
     +4.5518831737022717118459118963024228834256549046169D-15; ...
     -2.3707724863032665165864124459908452517841952628213D-18];

  b=[-1.7316469947045985818195362702472072931264780078198D0; ...
     +3.5449077018110320545963349666822903655950989122448D0; ...
     -1.1341765026477007090902318648763963534367609960901D0; ...
     -3.9387863353455911717737055185358781839945543469386D-1; ...
     +8.1979576499209751767648549925405403615420597059310D-2; ...
     +7.8775726706911823435474110370717563679891086938773D-3; ...
     -1.1577977635714663776652308016403069537515868809059D-3; ...
     -5.3588929732593077166989190728379295020334072747464D-5; ...
     +5.9806967430793448927326299487438117502610053026081D-6; ...
     +1.6539793127343542335490490965549165129732738502304D-7; ...
     -1.4719335240679294091760668290304035256638539447040D-8; ...
     -2.7338501036931474934695026389337463024351633888106D-10; ...
     +2.0078726603525024874472946222860416356501683654204D-11; ...
     +2.6961046387506385537174582238005387597979915077027D-13; ...
     -1.6760795833721868880525746902531471557190633459574D-14; ...
     -1.7118124690480244785507671262225642919352327033033D-16; ...
     +9.1839792232715994576195555638833867759620923522355D-18];

% uncomment these lines if cheval is used instead of chebpols  
%  ceven0(1) = ceven0(1)*2;
%  codd0(1)  = codd0(1)*2;
%  clog0(1)  = clog0(1)*2;

  
  feven=zeros(size(x));
  fodd=zeros(size(x));
  flog=zeros(size(x));

  ind=find(x<4/5);

  if ~isempty(ind)
    a = a/2;
    b = b/2;

    x2 = x(ind).^2;

    m2 = 9;
    tmp = a(m2)*ones(size(x2));
    for i=m2-1:-1:1
      tmp=tmp.*x2+a(i);
    end
    flog(ind)=tmp;
  
    m = 17;

    tmp = b(m-1)*ones(size(x2));
    for i=m-3:-2:1
      tmp = tmp.*x2+b(i);
    end
    fodd(ind)=tmp;
    
    tmp = b(m)*ones(size(x2));
    for i=m-2:-2:1
      tmp = tmp.*x2+b(i);
    end
    feven(ind)=tmp;
  end

% ind=intersect(find(x>=4/5),find(x<=2));
% 
% if ~isempty(ind)
%    
% neven = 9; 
% nodd  = 9; 
% nlog  = 9; 
% % neven = 11; 
% % nodd  = 11; 
% % nlog  = 11;
% L = 2/sqrt(2);
% L = 2;
% 
% t = x(ind).^2/L^2-1;
% 
% % t = x.^2/2-1;
% pols=chebpols(t,neven);
% feven(ind)=pols*ceven';
% fodd(ind)=pols*codd';
% flog(ind)=pols*clog';
% % ceven(1) = ceven(1)*2;
% % codd(1)  = codd(1)*2;
% % clog(1)  = clog(1)*2; 
% % feven(ind) = cheval(neven,ceven,t);
% % fodd(ind)  = cheval(nodd,codd,t);
% % flog(ind)  = cheval(nlog,clog,t);
% 
% end

  ind=find(x>=4/5 & x<=10);
% neven = 11; 
% nodd  = 11; 
% nlog  = 11;
  if ~isempty(ind)
    neven = 14; 
    nodd  = 13; 
    nlog  = 14;
    
    L = 10/sqrt(2);

% L = 2/sqrt(2);
    t = x(ind).^2/L^2-1;

%    feven(ind) = cheval(neven,ceven0,t);
%    fodd(ind)  = cheval(nodd,codd0,t);
%    flog(ind)  = cheval(nlog,clog0,t);
    pols=chebpols(t,neven);
%    size(t)
%    size(pols)
%    size(ceven0)
    feven(ind)=pols*ceven0;
    fodd(ind)=pols(:,1:nodd+1)*codd0;
    flog(ind)=pols*clog0;
  end

  function flog =jm1log(x)
  clog0 = [-.5001323317427930E+01;  -.7493821150778837E+01; ...
	       -.5102067942811160E+00;  0.2508222355964408E+01; ...
	       -.4427800206422171E+00;  0.3019820668279420E-01; ...
	       -.1067673263388026E-02;  0.2247303511677814E-04; ...
	       -.3065868576163888E-06;  0.2875538347259317E-08; ...
	       -.1937394988871976E-10;  0.9702899915931817E-13; ...
	       -.3712968268530488E-15;  0.1110500759672965E-17; ...
	       -.2625105260334293E-20];

  a=[-2.0000000000000000000000000000000000000000000000000D0; ...
     +1.0000000000000000000000000000000000000000000000000D0; ...
     -4.1666666666666666666666666666666666666666666666667D-2; ...
     +4.6296296296296296296296296296296296296296296296296D-4; ...
     -2.0667989417989417989417989417989417989417989417989D-6; ...
     +4.5928865373309817754262198706643151087595532039976D-9; ...
     -5.7990991632966941608916917558892867534842843484819D-12; ...
     +4.5518831737022717118459118963024228834256549046169D-15; ...
     -2.3707724863032665165864124459908452517841952628213D-18];
% uncomment this line if cheval or mycheval is used
%  clog0(1)  = clog0(1)*2;
  
  flog=zeros(size(x));

  ind=find(x<4/5);

  if ~isempty(ind)
    a = a/2;
    x2 = x(ind).^2;

    m2 = 9;
    tmp = a(m2)*ones(size(x2));
    for i=m2-1:-1:1
      tmp=tmp.*x2+a(i);
    end
    flog(ind)=tmp;
  end

  ind=find(x>=4/5 & x<=10);
  if ~isempty(ind)
    nlog  = 14;
    
    L = 10/sqrt(2);
    t = x(ind).^2/L^2-1;
    
    flog(ind)  = chebpols(t,nlog)*clog0; %mycheval(nlog,clog0,t);
  end

  function fodd =jm1abs(x)
  codd0 = [0.2762625360277227E+00;  0.3936070023845599E+00; ...
           0.1418765951993083E+01;  -.4271154385223360E+00; ...
	       0.4189464696930939E-01;  -.1968910398647824E-02; ...
	       0.5248267880174669E-04;  -.8767988412756958E-06; ...
	       0.9823332711469947E-08;  -.7755067024809453E-10; ...
	       0.4481315148667998E-12;  -.1953791457550506E-14; ...
	       0.6588109029923584E-17;  -.1753990524488704E-19];

  b=[-1.7316469947045985818195362702472072931264780078198D0; ...
     +3.5449077018110320545963349666822903655950989122448D0; ...
     -1.1341765026477007090902318648763963534367609960901D0; ...
     -3.9387863353455911717737055185358781839945543469386D-1; ...
     +8.1979576499209751767648549925405403615420597059310D-2; ...
     +7.8775726706911823435474110370717563679891086938773D-3; ...
     -1.1577977635714663776652308016403069537515868809059D-3; ...
     -5.3588929732593077166989190728379295020334072747464D-5; ...
     +5.9806967430793448927326299487438117502610053026081D-6; ...
     +1.6539793127343542335490490965549165129732738502304D-7; ...
     -1.4719335240679294091760668290304035256638539447040D-8; ...
     -2.7338501036931474934695026389337463024351633888106D-10; ...
     +2.0078726603525024874472946222860416356501683654204D-11; ...
     +2.6961046387506385537174582238005387597979915077027D-13; ...
     -1.6760795833721868880525746902531471557190633459574D-14; ...
     -1.7118124690480244785507671262225642919352327033033D-16; ...
     +9.1839792232715994576195555638833867759620923522355D-18];

% uncomment this line if cheval or mycheval is used
%  codd0(1)  = codd0(1)*2;

  fodd=zeros(size(x));

  ind=find(x<4/5);

  if ~isempty(ind)
    b = b/2;

    x2 = x(ind).^2;

    m = 17;

    tmp = b(m-1)*ones(size(x2));
    for i=m-3:-2:1
      tmp = tmp.*x2+b(i);
    end
    fodd(ind)=tmp;
  end

  ind=find(x>=4/5 & x<=10);
  if ~isempty(ind)
    nodd  = 13; 
    
    L = 10/sqrt(2);

    t = x(ind).^2/L^2-1;

    fodd(ind)  = chebpols(t,nodd)*codd0; %mycheval(nodd,codd0,t);
  end

  function pols=chebpols(x,n)
  pols=zeros(length(x),n+1);

  pols(:,1)=1;
  if n == 0
    return;
  end

  pols(:,2)=x;

  for k=1:n-1
    pols(:,k+2)=2*x.*pols(:,k+1)-pols(:,k);
  end

  function f=mycheval(n,coefs,x)
  Tkm1=ones(size(x));
  f=coefs(1)*Tkm1/2;
    
  if n==0
    return;
  end

  Tk=x;
  f=f+coefs(2)*Tk;
  if n==1
    return
  end

  for k=1:n-1
    Tkp1=2*x.*Tk-Tkm1;
    f=f+coefs(k+2)*Tkp1;
    Tkm1=Tk;
    Tk=Tkp1;
  end
    
  function [sinter,sinterdiff]=rightdivide(t1,t2,targ,hmax,rmax)
  dt=t2-t1
  dd=t1-targ
  rmax
  hmax
  if dd<rmax && dt>hmax
      nlevel=floor(log2(dt/hmax))
      sinter=zeros(nlevel+2,1);
      sinter(1:2)=[t1;t2];
      for i=1:nlevel
          sinter(3:end)=sinter(2:end-1);
          sinter(2)=(sinter(1)+sinter(2))/2;
      end
      sinterdiff=diff(sinter);
  else
      sinter=[t1;t2];
      sinterdiff=diff(sinter);
  end

  function [sinter,sinterdiff]=leftdivide(t1,t2,targ,hmax,rmax)
  dt=t2-t1
  dd=targ-t2
  rmax
  hmax
  if dd<rmax && dt>hmax
      nlevel=floor(log2(dt/hmax))
      sinter=zeros(nlevel+2,1);
      sinter(end-1:end)=[t1;t2];
      for i=1:nlevel
          sinter(1:end-2)=sinter(2:end-1);
          sinter(end-1)=(sinter(end-2)+sinter(end))/2;
      end
      sinterdiff=diff(sinter);
  else
      sinter=[t1;t2];
      sinterdiff=diff(sinter);
  end
    
  function [sinter,sinterdiff,npan,tind]=selfdivide(t1,t2,targ,hmax)
  dt=t2-t1;
  dd=targ-t1;
  if dt>hmax
      nlevel=ceil(log2(dt/hmax));
      h=dt/2^nlevel;
      tind=ceil(dd/h);

      npanmax=1000;
      tt=zeros(npanmax,1);
      tt(1:2)=[t1;t2];
      tl=t1;tr=t2;
      ind=2;
      ilength=2;
      % bisection for adaptive refinement
      while dd>h
          tc=(tl+tr)/2;
          ilength=ilength+1;
          tt(ind+1:ilength)=tt(ind:ilength-1);
          tt(ind)=tc;

          if targ>tl && targ<=tc
              tr=tc;
          else
              tl=tc;
              ind=ind+1;
          end
          dd=targ-tl;
      end
      % loop to make sure the refinement is level restricted
      maxit=100;
      npan=ilength-1;
      for k=1:maxit
          npanold=npan;
          for j=1:npanold
              lj=tt(j+1)-tt(j);
              if j>1
                  ll=tt(j)-tt(j-1);
              else
                  ll=dt;
              end
              if j<npanold
                  lr=tt(j+2)-tt(j+1);
              else
                  lt=dt;
              end
              if lj>2.05*ll || lj>2.05*lr
                  npan=npan+1;
                  tc=(tt(j)+tt(j+1))/2;
                  tt(j+2:npan+1)=tt(j+1:npan);
                  tt(j+1)=tc;
              end
          end
      end
      sinter=zeros(npan+1,1);
      sinter=tt(1:npan+1);
      clear tt;
      tind=0;
      for i=1:npan
          if targ>sinter(i)
              tind=tind+1;
          end
      end

      sinterdiff=diff(sinter);
  else
      npan=1;
      sinter=[t1;t2];
      sinterdiff=diff(sinter);
  end

