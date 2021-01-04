function v = abram0(x)
% evaluate the Abramowitz function of order zero, translation of
% the Fortran code by McLeod

% separates the logarithmic part when x is small

  ab0f = [-0.68121927093549469816d0, -0.78867919816149252495d0, ...
     0.5121581776818819543d-1, -0.71092352894541296d-3, ...
     0.368681808504287d-5, -0.917832337237d-8, 0.1270202563d-10, ...
    -0.1076888d-13, 0.599d-17];

  ab0g = [-0.60506039430868273190d0, -0.41950398163201779803d0, ...
      0.1703265125190370333d-1, -0.16938917842491397d-3, ...
      0.67638089519710d-6, -0.135723636255d-8, ...
      0.156297065d-11, -0.112887d-14, 0.55d-18];
  
  ab0h = [1.38202655230574989705d0, -0.30097929073974904355d0, ...
      0.794288809364887241d-2, -0.6431910276847563d-4, ...
      0.22549830684374d-6, -0.41220966195d-9, ...
      0.44185282d-12, -0.30123d-15, 0.14d-18];
  
  ab0as = [1.97755499723693067407d+0, -0.1046024792004819485d-1, ...
     0.69680790253625366d-3, -0.5898298299996599d-4, 0.577164455305320d-5, ...
    -0.61523013365756d-6, 0.6785396884767d-7, -0.723062537907d-8, ...
     0.63306627365d-9, -0.989453793d-11, -0.1681980530d-10, 0.673799551d-11,...
    -0.200997939d-11, 0.54055903d-12, -0.13816679d-12, 0.3422205d-13, ...
    -0.826686d-14, 0.194566d-14, -0.44268d-15, 0.9562d-16, -0.1883d-16, ...
     0.301d-17, -0.19d-18, -0.14d-18, 0.11d-18, -0.4d-19, 0.2d-19, -0.1d-19];

  gval0 = 0.13417650264770070909D+00;

  lnxmin = -708.3964D+00;
  nterma = 22;
  ntermf = 8;
  ntermg = 8;
  ntermh = 8;
  onerpi = 0.56418958354775628695D+00;
  rt3bpi = 0.97720502380583984317D+00;
  rtpib2 = 0.88622692545275801365D+00;
 
  xlow1 = 1.490116D-08;
 
  v=zeros(size(x));
  
  if sum(x<0)>0
    error('Abram0 - Fatal error: argument x<0');
  end

  v(x==0)=rtpib2;
  
  ind=intersect(find(x~=0),find(x<xlow1));
  if ~isempty(ind)
    v(ind)=rtpib2+x(ind).*(log(x(ind))-gval0);
  end
  
  ind=intersect(find(x>=xlow1),find(x<=2));
  if ~isempty(ind)
    t=x(ind).*x(ind)/2-1;
    fval=cheval(ntermf,ab0f,t);
    gval=cheval(ntermg,ab0g,t);
    hval=cheval(ntermh,ab0h,t);
    v(ind)=fval/onerpi+x(ind).*(log(x(ind)).*hval-gval);
  end
  
  ind=find(x>2);
  if ~isempty(ind)
    nu=3*(x(ind)/2).^(2/3);
    t=6./nu-1;
    asval=cheval(nterma,ab0as,t);
    asln=log(asval/rt3bpi)-nu;
    ind2=find(asln>=lnxmin);
    u=zeros(size(asln));
    u(ind2)=exp(asln(ind2));
    v(ind)=u;
  end
