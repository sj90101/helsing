a=63*3;
for i=1:1000
  a=a+10;
  if mod(a,5)==4 && mod(a,8)==1 && mod(a,6)==3 && mod(a,7)==0 && mod(a,9)==0
     a
  end
end