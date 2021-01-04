   function snowcone3
   close all
   format compact
   wid=1.7;
   nar=1.2;
   FS=14;
   junc=0.025;
   theta=pi/2;
%
   figure(1)
%  *** first image  ***
   xshift=0;
   send=2*0.077;
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z),'b-','LineWidth',wid)
   hold on
   pinter=[0 send/4 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-1i*zp./abs(zp);
   for k=1:8
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a),'k','LineWidth',nar)
   end
   text('Interpreter','latex','String', ...
	'$\Gamma^{\star}_3=\Gamma^{\star}$','Position', ...
	[0.2 0],'FontSize',FS)
%
%  *** second image ***
   xshift=0.7;
   send=send/2;
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z),'b-','LineWidth',wid)
   hold on
   pinter=[0 send/4 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-1i*zp./abs(zp);
   for k=1:8
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a),'k','LineWidth',nar)
   end
   text('Interpreter','latex','String','$\Gamma^{\star}_2$','Position', ...
	[0.84 0],'FontSize',FS)
%
%  *** third image ***
   xshift=1.2;
   send=send/2;
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z),'b-','LineWidth',wid)
   hold on
   pinter=[0 send/4 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-1i*zp./abs(zp);
   for k=1:8
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a),'k','LineWidth',nar)
   end
   text('Interpreter','latex','String','$\Gamma^{\star}_1$','Position', ...
	[1.3 0],'FontSize',FS)
   axis([-0.2 1.5 -0.4 0.4])
   axis equal
   axis off
   
   function zout=zfunc(s,theta)
   zout=sin(pi*s).*exp(1i*theta*(s-0.5));

   function zpout=zpfunc(s,theta)
   zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));

