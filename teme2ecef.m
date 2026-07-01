function ecef=teme2ecef(teme,gmst)
%%
r11=cos(gmst); r12=sin(gmst); r13=0;
r21=-sin(gmst); r22=cos(gmst); r23=0;
r31=0; r32=0; r33=1;

ecef1=r11.*teme(:,1)+r12.*teme(:,2)+r13.*teme(:,3);
ecef2=r21.*teme(:,1)+r22.*teme(:,2)+r23.*teme(:,3);
ecef3=r31.*teme(:,1)+r32.*teme(:,2)+r33.*teme(:,3);

ecef=[ecef1 ecef2 ecef3];
end