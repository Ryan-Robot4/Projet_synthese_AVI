%%
clear all
close all
%bdclose all %Close any or all Simulink systems
clc
%warning('off')

%============================================
%-------------------------
%Conversion des donnees
KTS2MS = 1852 / 3600;
FL2M = 30.48 ;
RAD2DEG = 180/pi; 
DEG2RAD = pi/180.; 
FPM2MS = 0.3048/60;

gGravite = 9.80665; % m/s^2

%-------------------------
% Indexation des composantes du vecteur d'etat
iy = 1; % m
ihp = 2; % m
iVa = 3;  % m/s
ialpha = 4; % rad
itheta = 5; % rad
iq = 6; % rad/sec
TOTAL_SV = 6;

%-------------------------
% Indexation des composantes du vecteur de commande
idPHR = 1;
ithr = 2;
idelevator = 3;
TOTAL_CMD = 3;

%============================================
groupe = 'bravo'; %rentrer son groupe
[aircraftChosen, aircraftName, hTrimFL, Eas_KTS, ms, km] = utGetTrimPoint(groupe);

VaTrim = utEas2Tas(Eas_KTS*KTS2MS, hTrimFL*FL2M);
hTrim = hTrimFL*FL2M;
dthrIdle = 0.1;
trimVal = utComputeTrimIdle(hTrim,VaTrim,aircraftChosen,km,ms,dthrIdle);%trim thrust idle
alphaTrim = trimVal(2);
thetaTrim = trimVal(3);
xe = [0, hTrim, VaTrim, alphaTrim, thetaTrim, 0];
PHRTrim = trimVal(1);
ue = [PHRTrim, dthrIdle, 0];
[A,B,C,D] = linmod('acDynModel_ToLinearize',xe,ue);
A4 = A(iVa:iq,iVa:iq);
B4 = B(iVa:iq,idelevator);
C4 = [0,0,1,0];
D4 = 0;
[F1num,F1den] = ss2tf(A4,B4,C4,D4);
F1 = tf(F1num,F1den);
% eig(A4)
% damp(F1)
%rlocus(-F1)

tr = 3;
D = 0.05;
Kp_bypass = -4.74;
[Kp, Ki, Kd, m, w0, dp] = utWang(F1,tr,D,Kp_bypass);
FTBF_In = feedback(F1, tf([Kd,0],1));
FTBF = feedback(tf([Kp,Ki],[1,0])*FTBF_In,1);
polesFTBF = pole(FTBF);
zerosFTBF = zero(FTBF);
q0 = real(prod(polesFTBF(1:4)));
Cpf1 = tf(q0*[1, -polesFTBF(5)], FTBF.num{1});
[z,p,k0] = tf2zpk(FTBF.num{1},FTBF.den{1});
Ntilde = k0*conv([1, -zerosFTBF(1)],[1, -zerosFTBF(2)]);
roots(Ntilde);
Cpf2 = tf(q0, Ntilde);
ke = 0.87;
FTBF0 = 1;
zed = ke*zerosFTBF(2);
d = -zed/FTBF0;
Cpf3 = tf(d, [1, -zed]);

[zCpf3,pCpf3,kCpf3] = zpkdata(Cpf3);
[A8,B8,C8,D8] = linmod('NonLineaireCtrlTheta_ToLinearise');

A6 = A8(iVa:end, iVa:end);
B6 = B8(iVa:end, 1);
C6 = [0,0,1,0,0,0];
D6 = 0;

[F2num,F2den] = ss2tf(A6,B6,C6,D6);
F2 = tf(F2num,F2den);
K2 = place(A6,B6,)










VaTrimFL = utEas2Tas(230*KTS2MS, 30*FL2M);
hTrimFL = 30*FL2M;
[trimValFL, fval, exitFlag] = utComputeTrimLevelFlight(hTrimFL,VaTrimFL, aircraftChosen, km, ms);

alphaTrimFL = trimValFL(2);
thetaTrimFL = alphaTrimFL;
xe = [0, hTrimFL, VaTrimFL, alphaTrimFL, thetaTrimFL, 0];
PHRTrimFL = trimValFL(1);
dthrFL = trimValFL(3);
ue = [PHRTrimFL, dthrFL, 0];
utAcDynamicsFunction(xe,ue,aircraftChosen,km,ms)
[A,B,C,D] = linmod('acDynModel_ToLinearize',xe,ue);
