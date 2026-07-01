function [az,el,r]=azelsat(ecef_gs,ecef_sat)
    gs_sat=ecef_sat-ecef_gs;
    r=mnorm(gs_sat);
    rOS=ecef_sat./[mnorm(ecef_sat) mnorm(ecef_sat) mnorm(ecef_sat)];
    rRS=gs_sat./[mnorm(gs_sat) mnorm(gs_sat) mnorm(gs_sat)];
    rOR=ecef_gs./[mnorm(ecef_gs) mnorm(ecef_gs) mnorm(ecef_gs)];
    xelv=dot(rRS,rOR,2);
    el=rad2deg(asin(xelv));
    
    rZS=mcross(mcross(rOR,rOS),rOR);
    rZS=rZS./[mnorm(rZS) mnorm(rZS) mnorm(rZS)];
    rRE=mcross([zeros(size(rOR,1),1) zeros(size(rOR,1),1) ones(size(rOR,1),1)],rOR);
    rRE=rRE./[mnorm(rRE) mnorm(rRE) mnorm(rRE)];
    rRN=mcross(rOR,rRE);
    rRN=rRN./[mnorm(rRN) mnorm(rRN) mnorm(rRN)];
    azE=dot(rZS,rRE,2);
    azN=dot(rZS,rRN,2);
    az=90-rad2deg(atan2(azN,azE));
    az=mod(az,360);
end