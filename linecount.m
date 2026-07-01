function n=linecount(fi)
fid=fopen(fi);
n=0;
tline=fgetl(fid);
while ischar(tline)
  tline=fgetl(fid);
  n =n+1;
end
end