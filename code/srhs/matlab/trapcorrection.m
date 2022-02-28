  function trapcorrection
  format compact
  format long
  nq=16;
  T=Tinit16;
  W=Winit16;
  nq=8;
  T=linspace(-1,1,nq+1)';
  T=(T(1:end-1)+T(2:end))/2;
  W=2/nq*ones(nq,1);
  npan=20;
  nsub=100
% *** basic PW matrix ***
  [~,IPW]=IPinit(T,W);
% *** coarse mesh and grid on interval [0,1] ***
  sinter=linspace(0,1,npan+1)';
  sinterdiff=ones(npan,1)/npan; 
  [zcoa,wcoa]=zinit(sinter,sinterdiff,T,W);
% *** fine mesh and grid on interval [0,1] ***
  [sinterfin,sinterdiffin]=mysubdivide(sinter,sinterdiff,nsub);
  [zfin,wfin]=zinit(sinterfin,sinterdiffin,T,W);
% *** f and g on the fine grid ***
  ffin=f(zfin);
  gfin=g(zfin);
% *** g on the coarse grid ***
  gcoa=g(zcoa);
% *** weight-corrected f on the coarse grid ***
  fhat=fhatcomp(ffin,IPW,nsub,nq);
  fhat=[fhat; f(zcoa(nq+1:end))];
% *** reference value on fine grid ***
  Iref= (gfin.*ffin).'*wfin
% *** integration on coarse grid ***  
  Icomp=(gcoa.*fhat).'*wcoa
  
  function fout=f(x)
% *** some function singular at x=0 ***
  fout=1./x.^0.6+log(x).^2;
  %fout=ones(size(x));

  function gout=g(x)
% *** some smooth function ***
  gout=1+3*x-2*x.^2;
  
  function [sinter,sinterdiff]=mysubdivide(sinter,sinterdiff,nsub)
  for k=1:nsub
    sinter=[sinter(1); (sinter(1)+sinter(2))/2; sinter(2:end)];
    sinterdiff=[sinterdiff(1)/2; sinterdiff(1)/2; sinterdiff(2:end)];
  end

  function [z,w]=zinit(sinter,sinterdiff,T,W)
  Ng=length(T);
  npan=length(sinterdiff);
  z=zeros(Ng*npan,1);
  w=zeros(Ng*npan,1);
  for k=1:npan
    myind=(k-1)*Ng+(1:Ng);
    sdif=sinterdiff(k)/2;
    z(myind)=(sinter(k)+sinter(k+1))/2+sdif*T;
    w(myind)=sdif*W;
  end

  function fhat=fhatcomp(ffin,IPW,nsub,Ng)
  PW=IPW;
  if nsub==1
    fhat=PW.'*ffin;
  else
    fhat=PW(Ng+1:2*Ng,:).'*ffin(nsub*Ng+1:(nsub+1)*Ng);
    for k=nsub-2:-1:1
      PW=IPW*PW(1:Ng,:);
      fhat=fhat+PW(Ng+1:2*Ng,:).'*ffin((k+1)*Ng+1:(k+2)*Ng);    
    end
    PW=IPW*PW(1:Ng,:);
    fhat=fhat+PW.'*ffin(1:2*Ng);  
  end
  
  function [IP,IPW]=IPinit(T,W)
  N=length(T);
  A=ones(N);
  AA=ones(2*N,N);
  T2=[T-1;T+1]/2;
  W2=[W;W]/2;
  for k=2:N
    A(:,k)=A(:,k-1).*T;
    AA(:,k)=AA(:,k-1).*T2;   
  end
  IP=AA/A;
  IPW=IP.*(W2./W');
  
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
