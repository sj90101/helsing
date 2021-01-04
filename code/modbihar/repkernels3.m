function [K1,K2]=repkernels3(ztarg,z,zp,lambda)
% kernels for the representation of the solution
zm = ztarg-z;
r1=abs(zm);
r2=r1.*r1;
r4=r2.*r2;

rnu=(imag(zp).*real(zm)-real(zp).*imag(zm))./abs(zp);
rnu2=rnu.*rnu;
rnu3=rnu.*rnu2;

x=lambda*r1;

k0=besselk(0,x);
k1=besselk(1,x);
zk1=x.*k1;
    
c0=k0+2./x.*k1-2./x.^2;
c1=3*c0+zk1+1/2;
c2=4*c0+zk1;

ind = find(x<1e-2);
if ~isempty(ind)
    gamma=0.57721566490153286061;
    lnx=log(2./x(ind))-gamma;
    x2=x(ind).^2;
    x4=x2.^2;
    x6=x2.*x4;
    
    c0(ind)=-1/2+1/8*(lnx+3/4).*x2+1/96*(lnx+17/12).*x4+1/3072*(lnx+43/24).*x6;
    c1(ind)=-1/8*(lnx-1/4).*x2-1/32*(lnx+13/12).*x4-1/3072*(5*lnx+191/24).*x6;
    c2(ind)=-1+1/8*x2-1/48*(lnx+11/12).*x4-1/768*(lnx+37/24).*x6;
end

K1=(-rnu./r2.*c1+rnu3./r4.*c2)*2/pi;
K2=-2/pi*(1/2-rnu2./r2).*c0;

end

