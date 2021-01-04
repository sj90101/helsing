function testjm1old
n=100000;
a=load('../../fortran/examples/fort.21');
b=load('~/BitBucket/boltzmann/code/couette/adaptive/ver4/abramval.txt');
x=load('~/BitBucket/boltzmann/code/abramowitz/mathematica/xm1test.txt');
fex=load('~/BitBucket/boltzmann/code/abramowitz/mathematica/jm1test.txt');
xquad=b(:,1);
xsj=a(:,1);
norm(x-xquad)/norm(x)
norm(x-xsj)/norm(x)
fsjquad=a(:,2);
% x=(rand(n,1)+1)/2;
% x=logspace(-10,0)';
%x=0.2;
% x=a(:,1);
% xm=b(:,1);
% 
% fexm=b(:,2);
% %n=length(x)
% %x=x(n/2:end);
% %x(1)
% %fex=a(n/2:end,5);
% fex=a(:,2);
fml=abramm1(x);
fmlquad=b(:,2);
[feven,fodd,flog]=jm1parts(x);
fsj=feven+fodd.*x+flog.*log(x);
% [x f2-f1 f2-fex];
%f2=fodd+flog.*log(x);
% norm(x-xm)/norm(x)
% [merr,I]=max(abs((fex-fexm)./fex))
% %[x(I) fex(I) fexm(I)]
% norm((f2-fex)./fex,Inf)
% [merr,I]=max(abs((f1-fexm)./fexm))
% %[x(I) f1(I) fexm(I)]
% error=norm((f2-f1)./f1,Inf)
% max(f1)
% [f,I]=max(f2)
% x(I)
[merr,I]=max(abs((fsj-fex)./fex))
err=abs((fsj-fex)./fex);
figure
loglog(x,err)
norm((fsjquad-fex)./fex)
%[x(I) fsj(I) fex(I)]
[merr,I]=max(abs((fml-fex)./fex))
errml=abs((fml-fex)./fex);
errml(errml==0)=eps;
figure
loglog(x,errml)
%[x(I) fml(I) fex(I)]
max(abs((fmlquad-fex)./fex))
max(abs((fmlquad-fml)./fex))