function gmstrad=cgmst(ye,mo,da,ho,mi,se)
%%
j2000=[2000,01,01,12,00,00];
homise0=zeros(length(ye),3);
tu=(juliandate([ye,mo,da,homise0])-juliandate(j2000))/36525;
gst0=((-0.0000062*tu+0.093104).*tu+8640184.812866).*tu+24110.54841;
t=juliandate(ye,mo,da,ho,mi,se)-juliandate([ye,mo,da,homise0]);
trad=t*86400*1.00273790934;
gmstrad=mod(gst0+trad,86400)/86400*2*pi;
end