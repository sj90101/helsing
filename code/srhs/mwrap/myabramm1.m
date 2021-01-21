function f=myabramm1(z,ifexpon)
ifexpon = double(ifexpon);            % crucial even though it's int type in Fortran
if ~isvector(z), error('z must be a row or column vector'); end
N = numel(z);
% Code for calling the Fortran function, using same variable names as for
% MATLAB.
% Notes: 1) there is a trailing semicolon; it looks like a C call to Fortran.
% 2) For dcomplex I have had more success with inout than a plain input.
mex_id_ = 'abramm1(io dcomplex[], o dcomplex[x], i int)';
[z, f] = gateway(mex_id_, z, ifexpon, N);
