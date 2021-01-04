function f=cheval (n, a, t)
%
% converted to matlab code by Shidong Jiang on 10/01/2018
% *****************************************************************************80
% 
%  CHEVAL evaluates a Chebyshev series.
% 
%   Discussion:
% 
%     This function evaluates a Chebyshev series, using the
%     Clenshaw method with Reinsch modification, as analysed
%     in the paper by Oliver.
% 
%   Modified:
% 
%     07 August 2004
% 
%   Author:
% 
%     Allan McLeod,
%     Department of Mathematics and Statistics,
%     Paisley University, High Street, Paisley, Scotland, PA12BE
%     macl_ms0@paisley.ac.uk
% 
%   Reference:
% 
%     Allan McLeod,
%     Algorithm 757, MISCFUN: A software package to compute uncommon
%       special functions,
%     ACM Transactions on Mathematical Software,
%     Volume 22, Number 3, September 1996, pages 288-301.
% 
%     J Oliver,
%     An error analysis of the modified Clenshaw method for
%     evaluating Chebyshev and Fourier series,
%     Journal of the IMA,
%     Volume 20, 1977, pages 379-391.
% 
%   Parameters:
% 
%     Input, integer N, the number of terms in the sequence.
% 
%     Input, real ( kind = 8 ) A(0:N), the coefficients of the Chebyshev series.
% 
%     Input, real ( kind = 8 ) T, the value at which the series is
%     to be evaluated.
% 
%     Output, real ( kind = 8 ) CHEVAL, the value of the Chebyshev series at T.
% 
  test=0.6;
  f=zeros(size(t));
%
%  T <= -0.6, Reinsch modification.
%
  ind1=find(t<= -test);
  
  if ~isempty(ind1)

    tt = 2*(t(ind1) + 1);
    d1 = zeros(size(tt));
    u2 = d1;
    u1=u2;

    for i = n+1:-1:1
      d2 = d1;
      u2 = u1;
      d1 = tt .* u2 + a(i) - d2;
      u1 = d1 - u2;
    end

    f(ind1) = ( d1 - d2 ) / 2;
  end
%
%  -0.6 < T < 0.6, Standard Clenshaw method.
%
  ind2=intersect(find(t<test),find(t>-test));
  if ~isempty(ind2)
    tt=2*t(ind2);
    u0=zeros(size(tt));
    u1=u0;
    for i = n+1:-1:1
      u2 = u1;
      u1 = u0;
      u0 = tt .* u1 + a(i) - u2;
    end

    f(ind2) = ( u0 - u2 ) / 2;
  end
%
%  0.6 <= T, Reinsch modification.
%
  ind3=find(t>=test);
  tt=2*(t(ind3)-1);
  d1=zeros(size(tt));
  u1=d1;
  for i=n+1:-1:1
    d2 = d1;
    u2 = u1;
    d1 = tt .* u2 + a(i) + d2;
    u1 = d1 + u2;
  end
  f(ind3)=(d1+d2)/2;

