function ecef=lla2ecef(lon,lat,alt)
% input lon dan lat dalam degree, alt dalam km
a=6378137;
b=6356752.31424518;
e=sqrt((a^2-b^2)/a^2);
% e_=sqrt((a^2-b^2)/b^2);

lat=deg2rad(lat);
lon=deg2rad(lon);
alt=alt*1000;
Rn=a./(1-e^2*sin(lat).*sin(lat)).^0.5;

x=(Rn+alt).*cos(lat).*cos(lon);
y=(Rn+alt).*cos(lat).*sin(lon);
z=((ones(size(e))-e.*e).*Rn+alt).*sin(lat);

ecef=[x y z]/1000;
end