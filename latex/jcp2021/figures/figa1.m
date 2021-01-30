close all

figure(1)
r=ones(64);
k=zeros(96);
k2=k;

ind=17:80;
k(ind,ind)=r;
spy(k)
set(gca,'xtick',[])
set(gca,'xticklabel',[])
set(gca,'ytick',[])
set(gca,'yticklabel',[])
xlabel('')
print('figa1a.eps','-depsc')

spy(1-k)
set(gca,'xtick',[])
set(gca,'xticklabel',[])
set(gca,'ytick',[])
set(gca,'yticklabel',[])
xlabel('')
print('figa1b.eps','-depsc')

ind1=1:16;
ind2=81:96;
k2(ind1,ind1)=eye(16);
k2(ind2,ind2)=eye(16);
figure(2)
spy(k2)
set(gca,'xtick',[])
set(gca,'xticklabel',[])
set(gca,'ytick',[])
set(gca,'yticklabel',[])
xlabel('')
print('figa1c.eps','-depsc')
