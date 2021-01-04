function MK=wholematc(LogC,zs,zp,kappa,whts,sinterdiff,lambda,N)
% Construct the full interaction matrix for the first Dirichlet
% problem (i.e., u and du/dn are specified on the boundary)
% of the modified biharmonic equation.
% K11 = K1 = G_2, K12 = K2 = G_1, where G_1 and G_2 are
% the kernels defined in S. Jiang et. al. 2013 JCP paper.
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
    K11(m,:) = (t1.*c1+t2.*c2)/pi.*whts';
    
    t0=-1/pi*(1/2-rnu2./r2);
    K12(m,:) = t0.*c0.*whts';

    t3=-nunux;
    t4=3*nunux.*rnu2./r2;
    t5=rnux.*rnu./r2;
    t6=-rnux.*rnu3./r4;
    K21(m,:) = (t3.*c1 + t4.*c2 + t5.*c3 + t6.*c4)/pi./r2.*whts';    
    
    t7=2*rnu.*nunux;
    t8=rnux/2;
    t9=-rnux.*rnu2./r2;
    K22(m,:) = (t7.*c0 + t8.*c5 + t9.*c2)/pi./r2.*whts';
    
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
        c4lg(ind) = -z6/384.*(1+z2/20+z4/960);
        c5lg(ind) = z2/4.*(1+z2/6+z4/128+z6/5760);
    end
    
    K11lg = (t1(myind).*c1lg + t2(myind).*c2lg)/pi;

    K12lg = t0(myind).*c0lg;
    
    K21lg = ( t3(myind).*c1lg + t4(myind).*c2lg ...
        + t5(myind).*c3lg + t6(myind).*c4lg )/pi./r2(myind);
    
    K22lg = ( t7(myind).*c0lg + t8(myind).*c5lg ...
        + t9(myind).*c2lg )/pi./r2(myind);
    
    % adding the correction for the logarithmic singularity
    K11(m,myind) = K11(m,myind) + K11lg.*LogC(m,myind).*whts(myind)';
    K12(m,myind) = K12(m,myind) + K12lg.*LogC(m,myind).*whts(myind)';
    K21(m,myind) = K21(m,myind) + K21lg.*LogC(m,myind).*whts(myind)';
    K22(m,myind) = K22(m,myind) + K22lg.*LogC(m,myind).*whts(myind)';
end
% diagonal terms
K11(1:N+1:end) = 0;
K12(1:N+1:end) = 1/(4*pi)*whts;
    
tmp=-lambda^2/8/pi*(log(lambda/2)+0.25+0.5772156649015328606);
for m=1:N
    dsd=sinterdiff(fix((m-1)/16)+1)/2;
    K21(m,m)=( -3/(4*pi)*kappa(m)^2+tmp ...
        -lambda^2*( LogC(m,m)+log( dsd*abs(zp(m)) ) )/8/pi )*whts(m);
end
    
K22(1:N+1:end) = 1/(2*pi)*kappa.*whts;
% multiply by [2I 0; 4Kappa 2I] from left so that 
% the diagonal term is the identity matrix instead of the original 
% matrix [0.5I 0; -Kappa 0.5I].
for m=1:N
    K21(m,:)=4*kappa(m)*K11(m,:)+2*K21(m,:);
    K22(m,:)=4*kappa(m)*K12(m,:)+2*K22(m,:);
end
K11 = 2*K11;
K12 = 2*K12;
MK=[K11, K12; K21, K22]; % assembel the matrix blocks
end

