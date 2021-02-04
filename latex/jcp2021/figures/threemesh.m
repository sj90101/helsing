   function threemesh
%  *** drawing the polygon ***
   close all
   format compact
   format long
   
   nlevel=3;
   level=1:nlevel;
   
   send=0.077/2*2.^(level-1);
   yshift=[0.65 0.4 0];
   xshift0=0.15;
   for i=1:nlevel
       snowcone(send(i),level(i),xshift0,yshift(i))
   end
      
   yshift0=-0.3;
   text(xshift0+0,yshift0,'type a','FontSize',10)
   text(xshift0+0.7,yshift0,'type b','FontSize',10)
   text(xshift0+1.4,yshift0,'type c','FontSize',10)
   
   xshift=-0.15;
   text(xshift,yshift(1),'level 1','FontSize',10)
   text(xshift,yshift(2),'level 2','FontSize',10)
   text(xshift,yshift(3),'level 3','FontSize',10)
  

   print -depsc threemeshes.eps 
   
   function snowcone(send,level,xshift0,yshift) 
   set(0,'DefaultAxesFontSize',16)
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
   xshift=0+xshift0;
   
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z)+yshift,'b-','LineWidth',wid)
   hold on
   pinter=[0 send*2.^(-level-1:0)];
   pinter=[pinter 1-fliplr(pinter)];
   zinter=zfunc(pinter,theta);
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-i*zp./abs(zp);
   for k=1:2*(level+3)
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a)+yshift,'k','LineWidth',nar)
   end

%
%  *** andra varvet ***
   xshift=0.7+xshift0;
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z)+yshift,'b-','LineWidth',wid)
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
     plot(real(a)+xshift,imag(a)+yshift,'k','LineWidth',nar)
   end

%
%  *** tredje varvet ***
   xshift=1.4+xshift0;
%   send=send/2
   s=linspace(0,send);
   s=[fliplr(1-s) s];
   z=zfunc(s,theta);
   plot(real(z)+xshift,imag(z)+yshift,'b-','LineWidth',wid)
   hold on
   pinter=[0 send/2 send];
   pinter=[pinter 1-fliplr(pinter)];
   zinter=zfunc(pinter,theta);
   z=zfunc(pinter,theta);
   zp=zpfunc(pinter,theta);
   nvec=-i*zp./abs(zp);
   for k=1:6
     a(1)=z(k)-junc*nvec(k);
     a(2)=z(k)+junc*nvec(k);     
     plot(real(a)+xshift,imag(a)+yshift,'k','LineWidth',nar)
   end
   
%    if level == 3
%      text(0.7,yshift-0.4,'level $i$','Interpreter','LaTeX', 'FontSize', 14)
%    elseif level == 2
%       text(0.7,yshift-0.4,'level $i-1$', 'Interpreter','LaTeX','FontSize', 14)
%    end
   
   axis([-0.1 2.0 -0.4 0.4])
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