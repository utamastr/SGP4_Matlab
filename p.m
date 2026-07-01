% t=datenum(tv);
% ye=tv(:,1); mo=tv(:,2); da=tv(:,3); ho=tv(:,4); mi=tv(:,5); se=tv(:,6);
% t=datenum([ye,mo,da,ho,mi,se]);
t=SystemTime;
[ye,mo,da,ho,mi,se]=datevec(t);
load TLE
a=fieldnames(TLE);
num_epoch=zeros(size(a));
line1=cell.empty;
line2=cell.empty;
for ai=1:length(a)
    num_epoch(ai)=TLE.(a{ai,1}).epoch;
    line1(ai)={TLE.(a{ai,1}).line1};
    line2(ai)={TLE.(a{ai,1}).line2};
end
z=knnsearch(num_epoch,t);
L1=char((line1(z))');
L2=char((line2(z))');
[R, V]=sgp4(L1,L2,ye,mo,da,ho,mi,se);
gmst=cgmst(ye,mo,da,ho,mi,se);
ecef=teme2ecef(R,gmst);
[lon, lat, alt]=ecef2lla(ecef(:,1),ecef(:,2),ecef(:,3));
lon=rad2deg(lon);
lat=rad2deg(lat);