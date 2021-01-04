%% Muller's method for root finding
function [z,niter,err] = muller(nmax,eps,theta,zt,z1,z2,z3)

% initialize variables
niter = 0;                      % counts iteration steps
err=100*eps;                    % percent error
if nargin == 4
x = rand(1,3);   % 3 initial guesses
z1 = x(1); z2 = x(2); z3 = x(3);
end

w1 = mullerfunc(z1,theta,zt);
w2 = mullerfunc(z2,theta,zt);
w3 = mullerfunc(z3,theta,zt);

% iterate until max iterations or tolerance is met
%while niter < nmax && (err>eps || abs(w3)>1e-30),
while niter < nmax && err>eps,    
    niter = niter + 1  ;        % update iteration step
    
    h1=z2-z1;
    h2=z3-z2;
    lambda=h2/h1;
    g=w1*lambda*lambda-w2*(1+lambda)*(1+lambda)+w3*(1+2*lambda);
    det=g*g-4*w3*(1+lambda)*lambda*(w1*lambda-w2*(1+lambda)+w3);
    
    h1=g+sqrt(det);
    h2=g-sqrt(det);
    %    
    if (abs(h1)>abs(h2))
        lambda=-2*w3*(1+lambda)/h1;
    else
        lambda=-2*w3*(1+lambda)/h2;
    end
    
    z1=z2;
    w1 = w2;
    z2=z3;
    w2 = w3;
    z3 = z2+lambda*(z2-z1);
    w3 = mullerfunc(z3,coef,nord,val);

    err=abs((z3-z2)/z3);    
end
z=z3;

end
%
%
%
function f = mullerfunc(x,theta,zt)
% return the value of the Legendre expansion of order n at x,
% the expansion coefficients are given by coef.
z=zfunc(x,theta);
zp=zpfunc(x,theta);
f = real((zt-z)*conj(zp));
end
