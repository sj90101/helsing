  function pols = legepols(x,n)
  % return values of legendre polynomial p_0(x), p_1(x), ..., p_n(x)
  m=length(x);
  pols=ones(m,n+1);

  pk=ones(m,1);
  pkp1=x;

  if n == 0 
    return
  end

  pols(:,2)=x;
  if n == 1
    return
  end

  for k=1:n-1
    pkm1=pk;
    pk=pkp1;
    pkp1=( (2*k+1)*x.*pk - k*pkm1 )/(k+1);
    pols(:,k+2)=pkp1;
  end


