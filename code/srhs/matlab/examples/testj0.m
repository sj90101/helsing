function testj0
b=load('~/BitBucket/boltzmann/code/couette/adaptive/ver4/abram0val.txt');

x=b(:,1);
fex=b(:,2);

fcomp=abram0(x);

max(abs((fcomp-fex)./fex))