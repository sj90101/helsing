function [pol,der] = legepol(x,n)
% 
pol=1;
der=0;
if n==0
    return
end

pol=x;
der=1;
if n==1
    return
end

pk=1;
pkp1=x;

for k=1:n-1
    pkm1=pk;
    pk=pkp1;
    pkp1=( (2*k+1)*x*pk - k*pkm1 )/(k+1);
end

pol=pkp1;
der=n*(x*pkp1-pk)/(x^2-1);

return

end

