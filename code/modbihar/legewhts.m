function [ts, whts]=legewhts(n)

eps=1d-15;
h=pi/(2*n);

ts=cos(h*(1:2:2*n-1));
ts(floor(n/2)+1)=0;
for i=1:floor(n/2)
    xk=ts(i);
    ifout=0;
    for k=1:10
            [pol,der,sum]=legepol_sum(xk,n);
            delta=-pol/der;
            xk=xk+delta;
            if abs(delta) < eps
                ifout=ifout+1;
            end
            if ifout == 3
                break;
            end
    end
    ts(i)=xk;
    ts(n-i+1)=-xk;
end

ts=sort(ts);
ts=ts';

if nargout == 1
    return
end

whts=zeros(n,1);
for i=1:floor((n+1)/2)
    [pol,der,sum]=legepol_sum(ts(i),n);
    whts(i)=1/sum;
    whts(n-i+1)=whts(i);
end
end
%
%
%
function [pol,der,sum]=legepol_sum(x,n)

sum=0;
pol=1;
der=0;
sum=sum+pol^2/2;
if n==0
    return;
end

pol=x;
der=1;
sum=sum+pol^2*1.5;
if n==1
    return
end


sum=0;

pkm1=1;
pk=x;
sum=sum+pkm1^2/2;
sum=sum+pk^2*1.5;

pk=1;
pkp1=x;
for k=1:n-1
    pkm1=pk;
    pk=pkp1;
    pkp1=( (2*k+1)*x*pk-k*pkm1)/(k+1);
    sum=sum+pkp1^2*(k+1.5);
end

pol=pkp1;
der=n*(x*pkp1-pk)/(x^2-1);
return

end

