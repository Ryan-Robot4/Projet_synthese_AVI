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
groupe = 'delta'
[aircraftChosen, aircraftName, hTrimFL, Eas_KTS, ms, km] = utGetTrimPoint(groupe);

[F0, lambda, lambdat, S, St, Lfus, lt, cbar, OWE, MTOW, Cx0, ki] = utAircraftData(aircraftChosen);

VaTrim = utEas2Tas(Eas_KTS*KTS2MS, hTrimFL*FL2M);
hTrim = hTrimFL*FL2M;
dthrIdle = 0.1;
trimVal = utComputeTrimIdle(hTrim,VaTrim,aircraftChosen,km,ms,dthrIdle); %trim thrust idle
xTrim = trimVal(1);
alphaTrim = trimVal(2);
thetaTrim = trimVal(3);

xe = [0,hTrim,VaTrim,alphaTrim,thetaTrim,0]'

ue = [xTrim;dthrIdle;0];
[A,B,C,D] = linmod('acDynModel_ToLinearize',xe,ue)

A4 = A([3,4,5,6],[3,4,5,6]);
B4 = B([3,4,5,6],idelevator);
C4 = [0,0,1,0];
[numftheta, denftheta] = ss2tf(A4,B4,C4,0);

D = 0.05;
ts = 3;

m = -log(D)/sqrt(pi^2 + log(D)^2);
w0 = 4/(m*ts);

Ftheta = tf(numftheta,denftheta);

dp = -m*w0+1i*w0*sqrt(1-m^2);
dpconj = -m*w0-1i*w0*sqrt(1-m^2);

K = place(A4,B4,[dp,dpconj,3*dp,3*dpconj])
Ameilleur = A4-B4*K

[numftheta2, denftheta2] = ss2tf(Ameilleur,B4,C4,0);

Ftheta2 = tf(numftheta2,denftheta2);

%figure
%rlocus(Ftheta2)

Kp = -4.87 %0.858;
[Kp, Ki, Kd, m, w0, dp] = utWang(Ftheta2, ts, D, Kp);

FTBF_IN = feedback(Ftheta2,tf([Kd,0],1));
FTBF = feedback(tf([Kp,Ki],[1,0])*FTBF_IN,1);
zerosFTBF = zero(FTBF);
polesFTBF = pole(FTBF);
q0 = real(prod(polesFTBF(1:4)))

Cpf = tf(q0*[1,-polesFTBF(5)],FTBF.num{1})

[z,p,k0] = tf2zpk(FTBF.num{1},FTBF.den{1}); %FTBF en détaillant les zéros et les poles de la FTBF en plus du coef dominant du num

Ntilde = k0*conv([1,-zerosFTBF(1)],[1,-zerosFTBF(2)]);
Cpftilde = tf(q0,Ntilde);

%Cpffinal = d/(s-z)
%Cpffinal*FTBF(0) = 1

ke = 50; % parce-que tkt ;p %1.07
%d = -z/1 %FTBF(0)
z0 = ke*zerosFTBF(3)
Cpffinal = tf(-z0,[1,-z0])
%Cpffinal = tf(ke*q0, k0*(-zerosFTBF(1))*[1, -ke*zerosFTBF(3)]); %pole 2, pole le plus lent


%[zCpffinal, pCpffinal, kCpffinal] = zpkdata(Cpffinal);

%-----------------------------
x0  = [xe; 0; 0];
sys = linmod('ModelePasBakaSableLin', x0, 0); %linmod qui marche pas même avec claude

A6 = sys.a(3:8,3:8);
B6 = sys.b(3:8,1);
C6 = [1,0,0,0,0,0];
D6 = 0;

vpA6 = eig(A6)

Aext = [A6,zeros(6,1); C6,0]; %extension du vecteur d'état pour y mettre l'intégrale de deltaVa - step
Bext = [B6; 0];

poledom = -1.3 + 0.5i; %magie de claude pour avoir des poles plus rapides que le pole dom
% [~,i] = sort(abs(vpA6))
% vpA6(i(1)) = []
% lent = find(real(vpA6) > -2.6)
% vpA6(lent) = -2 - 0.5*(1:numel(lent))

K6 = place(Aext, Bext, [poledom; conj(poledom); -1.5; -1.7; -2; -2.3; -2.6])

%observateur luenberger (jsp si ça s'écrit comme ça)

Cob = [zeros(4,2) eye(4)];          % mesure de theta, q, xPID, xCpf
rank(obsv(A6,Cob))                  % doit valoir 6

Q = diag([1e-1 1e-3 1e-4 1e-4 1e-4 1e-4]);
R = 1e-2*eye(4);
Lob = lqr(A6', Cob', Q, R)'
norm(Lob)
eig(A6 - Lob*Cob)
