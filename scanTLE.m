f=pwd;
fTLE=[f '\LA3_TLE.txt'];
TLEd=fopen(fTLE);
lif=linecount(fTLE);
for li=1:lif
    l=fgetl(TLEd);
    if l==-1
        break
    end
%     if strcmp(l(1),'1')==1
%         te=l(19:23);
        epochyear=str2double(l(19:20));
        depoch=str2double(l(21:32));
        tepoch=[epochyear+2000,01,depoch,00,00,00];
        sepoch=datestr(datenum(tepoch),'yyyy_mm_dd_HH_MM_SS');
%     end
    TLE.(['TLE_' sepoch]).epoch=datenum(tepoch);
    TLE.(['TLE_' sepoch]).line1=l;
    l=fgetl(TLEd);
    TLE.(['TLE_' sepoch]).line2=l;
    li=li+1;
end
save('TLE','TLE')