function [lon, lat, alt]=ecef2lla(x,y,z)
x=x*1000;
y=y*1000;
z=z*1000;

a=6378137;
b=6356752.31424518;
e=sqrt((a^2-b^2)/a^2);
e_=sqrt((a^2-b^2)/b^2);
p=sqrt(x.^2+y.^2);
te=atan((z*a)./(p*b));
lon=atan2(y,x);
lat=atan2((z+(e_^2)*b*(sin(te)).^3),(p-(e^2)*a.*(cos(te)).^3));
n=a./(sqrt(1-(e^2*sin(lat).^2)));
alt=(p./cos(lat)-n)/1000;
end