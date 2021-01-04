function [nodes,whts,u,v] = legeexps(n)

[nodes, whts]=legewhts(n);

if nargout < 3
    return
end

u=zeros(n);

for i=1:n
    u(:,i)=legepols(nodes(i),n-1);
end

v=u';

for i=1:n
    d=(2*i-1)/2;
    for j=1:n
        u(i,j)=v(j,i)*whts(j)*d;
    end
end

return

end

