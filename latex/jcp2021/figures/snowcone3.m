   function snowcone3
%  *** drawing the polygon ***
   close all
   format compact
   format long
   set(0,'DefaultAxesFontSize',12)
   set(0,'DefaultAxesLineWidth',1) 
%  *** small arrow pointing east***
   wid=1.7;
   nar=1.2;
   junc=0.025;
%  *** coarse mesh ***
   figure(1)
   s=linspace(0,1,200);
   theta=pi/2;
%  *** Här börjar det ***
   xshift=0
   send=2*0.077;
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z),'b-','LineWidth',wid)
   hold on
   pinter=[0 send/4 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   zinter=zfunc(pinter,theta);
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-i*zp./abs(zp);
   for k=1:8
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a),'k','LineWidth',nar)
   end
   text('Interpreter','latex','String','$\Gamma^{\star}_3=\Gamma^{\star}$','Position', ...
	[0.2 0],'FontSize',16)
%
%  *** andra varvet ***
   xshift=0.7
   send=send/2
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z),'b-','LineWidth',wid)
   hold on
   pinter=[0 send/4 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   zinter=zfunc(pinter,theta);
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-i*zp./abs(zp);
   for k=1:8
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a),'k','LineWidth',nar)
   end
   text('Interpreter','latex','String','$\Gamma^{\star}_2$','Position', ...
	[0.84 0],'FontSize',16)
%
%  *** tredje varvet ***
   xshift=1.2
   send=send/2
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z),'b-','LineWidth',wid)
   hold on
   pinter=[0 send/4 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   zinter=zfunc(pinter,theta);
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-i*zp./abs(zp);
   for k=1:8
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a),'k','LineWidth',nar)
   end
   text('Interpreter','latex','String','$\Gamma^{\star}_1$','Position', ...
	[1.3 0],'FontSize',16)
   
   axis([-0.2 1.5 -0.4 0.4])
   axis equal
   axis off

   
   function zout=zfunc(s,theta)
   zout=sin(pi*s).*exp(i*theta*(s-0.5));

   function zpout=zpfunc(s,theta)
   zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));

   function zpout=azpfunc(s)
   theta=pi/2;
   zpout=(pi*cos(pi*s)+1i*theta*sin(pi*s)).*exp(1i*theta*(s-0.5));
   zpout=abs(zpout);