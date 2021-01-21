  function f=abramm1new(x)
  f=zeros(size(x));
  for i=1:length(x)
    f(i)=real(myabramm1(x(i),1));
  end
