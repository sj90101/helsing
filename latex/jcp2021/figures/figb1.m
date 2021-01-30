close all

figure(1)
r=ones(64);
k=zeros(96);

ind=17:80;
k(ind,ind)=r;
spy(k)
hold on
spy(k==0,'r')
set(gca,'xtick',[])
set(gca,'xticklabel',[])
set(gca,'ytick',[])
set(gca,'yticklabel',[])
xlabel('')
print('figb1.eps','-depsc')

figure(2)
ind=1:64;
k2=zeros(96);
k2(ind,ind)=r;
spy(k2)
hold on
spy(k2==0,'r')
set(gca,'xtick',[])
set(gca,'xticklabel',[])
set(gca,'ytick',[])
set(gca,'yticklabel',[])
xlabel('')
print('figb2.eps','-depsc')
