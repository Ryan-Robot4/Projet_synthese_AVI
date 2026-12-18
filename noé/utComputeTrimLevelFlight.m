function [trimVal,fval,exitFlag] = utComputeTrimLevelFlight(hTrim,VaTrim,aircraftChosen,kmass,ms)
	iy = 1; % m
	ihp = 2; % m
	iVa = 3;  % m/s
	ialpha = 4; % rad
	itheta = 5; % rad
	iq = 6; % rad/sec
	TOTAL_SV = 6;
    
	function xdotTrim = setTrim(u)
		dPHR = u(1);
		x = zeros(TOTAL_SV,1); %state vector
		x(ihp) = hTrim; % m
		x(ialpha) = u(2); % rad
		x(itheta) = x(ialpha); % rad
        dthr = u(3);
		x(iVa) = VaTrim; % m/s
		delevator = 0;
		xdot = utAcDynamicsFunction(x,[dPHR;dthr;delevator], aircraftChosen,kmass,ms);
        
        Vedot = utGetEasDot(x(ihp), x(iVa), xdot(iVa), x(ialpha), x(itheta));
        
        xdotTrim = [Vedot; xdot(ialpha:iq)];
    end

	function xdotTrim = setTrimFzero(u)
        xdotTrim = norm(setTrim(u));
    end

    dPHRTrim0 = 0; %rad
    alphaTrim0 = 0; %rad
    thetaTrim0 = 0; %rad
    if true
        options = optimoptions('fsolve','Algorithm','levenberg-marquardt');
        [trimVal,fval,exitFlag] = fsolve(@setTrim,[dPHRTrim0;alphaTrim0;thetaTrim0],options);
    else
        [trimVal,fval,exitFlag] = fminsearch(@setTrimFzero, [dPHRTrim0;alphaTrim0;thetaTrim0]);
    end
end
