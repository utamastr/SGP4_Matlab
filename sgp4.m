function [R, V]=sgp4(line1,line2,ye,mo,da,ho,mi,se)

epochyear=str2double(cellstr(line1(:,19:20)));
depoch=str2double(cellstr((line1(:,21:32))));
tepoch=[epochyear+2000*ones(size(epochyear)) ones(size(epochyear)) depoch zeros(length(epochyear),3)];
t=juliandate([ye mo da ho mi se])-juliandate(tepoch);
tt=t*1440;

inclination=str2double(cellstr(line2(:,9:16)));
raascendingnode=str2double(cellstr(line2(:,18:25)));
b=cellstr(line2(:,27:33))';
c=sprintf('0.%s\n',b{:});
d=reshape(c,[],length(b));
eccentricity=str2double(cellstr(d'));
clear b c d
argumentofperigee=str2double(cellstr(line2(:,35:42)));
meananomaly=str2double(cellstr(line2(:,44:51)));
meanmotion=str2double(cellstr(line2(:,53:63)));

no=meanmotion*2*pi/1440;             %mean motion (TLE)
io=degtorad(inclination);             %inclination (TLE)
eo=eccentricity;                       %eccentricity (TLE)
omegao=degtorad(argumentofperigee);         %argument of perigee (TLE)
Mo=degtorad(meananomaly);             %mean anomally (TLE)
OMEGAo=degtorad(raascendingnode);         %RA of ascending node (TLE)

B=str2double(cellstr(line1(:,54:59)))*0.00001.*10.^str2double(cellstr(line1(:,60:61)));                        %drag coeff (TLE)

XKMPER=6378.135;            
aE=1;                       %equatorial radius
qos=1.88027916*10^-9;       %parameter for the SGP4 density function
so=1.01222928;               %parameter for the SGP4 density function
ke=0.743669161*10^-1;       %sqrt(GM)
k2=5.413080*10^-4;          %J2*aE^2/2
k4=0.62098875*10^-6;        %-3/8*J4*aE^4
J3=-0.253881*10^-5;
A3=-J3*aE^3;

a1=(ke./no).^(2/3);
delta1=3/2*(k2*(3*(cos(io)).^2-1))./(a1.^2.*(1-eo.^2).^(3/2));
ao=a1.*(1-delta1/3-delta1.^2-134/81*delta1.^3);
deltao=3/2*(k2*(3*(cos(io)).^2-1))./(ao.^2.*(1-eo.^2).^(3/2));
niio=no./(1+deltao);
aiio=ao./(1-deltao);

perigee=(aiio.*(1-eo)-aE)*XKMPER;

s=ones(size(perigee))*1.01222928;
qos=ones(size(perigee))*1.88027916*10^-9;
sstar=zeros(size(perigee));

sstar(perigee>98 & perigee<156)=aiio(perigee>98 & perigee<156).*(1-eo(perigee>98 & perigee<156))-so+aE;
qos(perigee>98 & perigee<156)=(((qos(perigee>98 & perigee<156)).^4).^(1/4)+so-sstar(perigee>98 & perigee<156));
s(perigee>98 & perigee<156)=sstar(perigee>98 & perigee<156);
sstar(perigee<=98)=20/XKMPER+aE;
qos(perigee<=98)=(((qos(perigee<=98)).^4).^(1/4)+so-sstar(perigee<=98));
s(perigee<=98)=sstar(perigee<=98);

% if perigee>98 && perigee<156
%     sstar=aiio*(1-eo)-s+aE;
%     qos=(((qo-s)^4)^(1/4)+s-sstar)^4;
%     s=sstar;
% elseif perigee<98
%     sstar=20/XKMPER+aE;
%     qos=(((qo-s)^4)^(1/4)+s-sstar)^4;
%     s=sstar;
% else
%     s=1.01222928;
%     qos=1.88027916*10^-9;
% end

theta=cos(io);
xi=1./(aiio-s);
betao=(1-eo.^2).^(1/2);
eta=aiio.*eo.*xi;
C2=qos.*xi.^4.*niio.*(1-eta.^2).^(-7/2).*(aiio.*(1+3/2*eta.^2+4*eo.*eta+eo.*eta.^3)...
    +3/2*k2.*xi./(1-eta.^2).*(-1/2+3/2*theta.^2).*(8+24*eta.^2+3*eta.^4));
C1=B.*C2;
C3=qos.*xi.^5.*A3.*niio.*aE.*sin(io)./(k2.*eo);
C4=2*niio.*qos.*xi.^4.*aiio.*betao.^2.*(1-eta.^2).^(-7/2).*...
    ((2*eta.*(1+eo.*eta)+eo/2+eta.^3/2)-...
    2*k2.*xi./(aiio.*(1-eta.^2)).*...
    (3*(1-3*theta.^2).*(1+3/2*eta.^2-2*eo.*eta-eo/2.*eta.^3)+...
    3/4*(1-theta.^2).*(2*eta.^2-eo.*eta-eo.*eta.^3).*cos(2*omegao)));
C5=2*qos.*xi.^4.*aiio.*betao.^2.*(1-eta.^2).^(-7/2).*(1+11/4.*eta.*(eta+eo)+eo.*eta.^3);
D2=4*aiio.*xi.*C1.^2;
D3=4/3*aiio.*xi.^2.*(17*aiio+s).*C1.^3;
D4=2/3*aiio.*xi.^3.*(221*aiio+31*s).*C1.^4;

%secular effects of atmospheric drag and gravitation
% for i=1:length(tt)
%     tto=tt(i);
MDF=Mo+(1+3*k2.*(-1+3*theta.^2)./(2.*aiio.^2.*betao.^3)+3*k2.^2*(13-78*theta.^2+...
    137.*theta.^4)./(160*aiio.^4.*betao.^7)).*niio.*tt;
omegaDF=omegao+(-3*k2.*(1-5*theta.^2)./(2*aiio.^2.*betao.^4)+3*k2.^2.*(7-114*...
    theta.^2+395*theta.^4)./(16*aiio.^4.*betao.^8)+5*k4.*(3-36*theta.^2+49*theta.^4)...
    ./(4*aiio.^4.*betao.^8)).*niio.*tt;
OMEGADF=OMEGAo+(-3*k2.*theta./(aiio.^2.*betao.^4)+3*k2.^2.*(4*theta-19*theta.^3)./...
    (2.*aiio.^4.*betao.^8)+5*k4.*theta.*(3-7*theta.^2)./(2*aiio.^4.*betao.^8)).*niio.*tt;
deltaomega=B.*C3.*(cos(omegao)).*tt;
deltaM=-2/3*qos.*B.*xi.^4.*aE./(eo.*eta).*((1+eta.*cos(MDF)).^3-(1+eta.*cos(Mo)).^3); %=-1.5478e+004
Mp=MDF+deltaomega+deltaM;
omega=omegaDF-deltaomega-deltaM;
OMEGA=OMEGADF-21/2*niio.*k2.*theta./(aiio.^2.*betao.^2).*C1.*tt.^2;
e=eo-B.*C4.*tt-B.*C5.*(sin(Mp)-sin(Mo));
a=aiio.*(1-C1.*tt-D2.*tt.^2-D3.*tt.^3-D4.*tt.^4).^2;
L=Mp+omega+OMEGA+niio.*(3/2*C1.*tt.^2+(D2+2*C1.^2).*tt.^3+...
    (3*D3+12*C1.*D2+10*C1.^3)/4.*tt.^4+(3*D4+12*C1.*D3+6*D2.^2+...
    30*C1.^2.*D2+15*C1.^4)/5.*tt.^5);
beta=sqrt(1-e.^2);
n=ke./a.^(3/2);

%long period periodic terms
axN=e.*cos(omega);
LL=A3.*sin(io)./(8*k2.*a.*beta.^2).*e.*cos(omega).*((3+5.*theta)./(1+theta));
ayNL=A3.*sin(io)./(4*k2.*a.*beta.^2);
LT=L+LL;
ayN=e.*sin(omega)+ayNL;

Uu=LT-OMEGA;
ew=Uu;
DELTAew=(Uu-ayN.*cos(ew)+axN.*sin(ew)-ew)./(-ayN.*sin(ew)-axN.*cos(ew)+1);
err=0.0001;
%20180730
% while abs(DELTAew) > err
%     DELTAew=(Uu-ayN*cos(ew)+axN*sin(ew)-ew)/(-ayN*sin(ew)-axN*cos(ew)+1);
%     ew=ew+DELTAew;
% end

while numel(find(abs(DELTAew)>err))~=0
    DELTAew(abs(DELTAew)>err)=(Uu(abs(DELTAew)>err)-ayN(abs(DELTAew)>err).*cos(ew(abs(DELTAew)>err))+ ...
        axN(abs(DELTAew)>err).*sin(ew(abs(DELTAew)>err))-ew(abs(DELTAew)>err))./ ...
        (-ayN(abs(DELTAew)>err).*sin(ew(abs(DELTAew)>err))-axN(abs(DELTAew)>err).*cos(ew(abs(DELTAew)>err))+1);
    ew(abs(DELTAew)>err)=ew(abs(DELTAew)>err)+DELTAew(abs(DELTAew)>err);
end

ecosE=axN.*cos(ew)+ayN.*sin(ew);
esinE=axN.*sin(ew)-ayN.*cos(ew);
eL=(axN.^2+ayN.^2).^(1/2);
pL=a.*(1-eL.^2);
r=a.*(1-ecosE);
rdot=ke.*sqrt(a)./r.*esinE;
rfdot=ke.*sqrt(pL)./r;
cosu=a./r.*(cos(ew)-axN+ayN.*esinE./(1+sqrt(1-eL.^2)));
sinu=a./r.*(sin(ew)-ayN-axN.*esinE./(1+sqrt(1-eL.^2)));
u=atan2(sinu,cosu);
DELTAr=k2./(2*pL).*(1-theta.^2).*cos(2*u);
DELTAu=-k2./(4*pL.^2).*(7*theta.^2-1).*sin(2*u);
DELTAOMEGA=3*k2.*theta./(2*pL.^2).*sin(2*u);
DELTAi=3*k2.*theta./(2*pL.^2).*sin(io).*cos(2*u);
DELTArdot=-k2.*n./pL.*(1-theta.^2).*sin(2*u);
DELTArfdot=k2.*n./pL.*((1-theta.^2).*cos(2*u)-3/2.*(1-3*theta.^2));

rk=r.*(1-3/2*k2.*sqrt(1-eL.^2)./pL.^2.*(3*theta.^2-1))+DELTAr;
uk=u+DELTAu;
OMEGAk=OMEGA+DELTAOMEGA;
ik=io+DELTAi;
rdotk=rdot+DELTArdot;
rfdotk=rfdot+DELTArfdot;

Mx=-sin(OMEGAk).*cos(ik);
My=cos(OMEGAk).*cos(ik);
Mz=sin(ik);
Nx=cos(OMEGAk);
Ny=sin(OMEGAk);
Nz=0;
% M=[Mx; My; Mz];
% N=[Nx; Ny; Nz];
% U=M*sin(uk)+N*cos(uk);
% V=M*cos(uk)-N*sin(uk);

Ux=Mx.*sin(uk)+Nx.*cos(uk);
Uy=My.*sin(uk)+Ny.*cos(uk);
Uz=Mz.*sin(uk)+Nz.*cos(uk);
Vx=Mx.*cos(uk)-Nx.*sin(uk);
Vy=My.*cos(uk)-Ny.*sin(uk);
Vz=Mz.*cos(uk)-Nz.*sin(uk);

% xyz=rk*U*XKMPER;
% x(i)=xyz(1);
% y(i)=xyz(2);
% z(i)=xyz(3);

x=rk.*Ux.*XKMPER;
y=rk.*Uy.*XKMPER;
z=rk.*Uz.*XKMPER;

xdot=(rdotk.*Ux+rfdotk.*Vx).*XKMPER/60;
ydot=(rdotk.*Uy+rfdotk.*Vy).*XKMPER/60;
zdot=(rdotk.*Uz+rfdotk.*Vz).*XKMPER/60;

% xyzdot=(rdotk*U+rfdotk*V)*XKMPER/60;
% xdot(i)=xyzdot(1);
% ydot(i)=xyzdot(2);
% zdot(i)=xyzdot(3);
% end
R=[x y z];
V=[xdot ydot zdot];
end