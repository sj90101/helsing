function testjm1
close all

b=load('~/BitBucket/boltzmann/code/couette/adaptive/ver4/abramval.txt');

x=b(:,1);
fex=b(:,2);

x=load('~/BitBucket/boltzmann/code/abramowitz/mathematica/xm1test.txt');
fex=load('~/BitBucket/boltzmann/code/abramowitz/mathematica/jm1test.txt');

fcomp1=abramm1(x);

[feven,fodd,flog]=jm1parts(x);
fcomp2=feven+fodd.*x+flog.*log(x);

rerr=abs((fcomp1-fex)./fex);
[merr,I]=max(rerr)
loglog(x,rerr)

x(I)
rerr=abs((fcomp2-fex)./fex);
[merr,I]=max(rerr)
x(I)
figure
loglog(x,rerr)