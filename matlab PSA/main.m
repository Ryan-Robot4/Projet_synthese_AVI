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

ke = 1; % parce-que tkt ;p %1.07
%d = -z/1 %FTBF(0)
z0 = ke*zerosFTBF(3)
Cpffinal = tf(-z0,[1,-z0])
%Cpffinal = tf(ke*q0, k0*(-zerosFTBF(1))*[1, -ke*zerosFTBF(3)]); %pole 2, pole le plus lent


%[zCpffinal, pCpffinal, kCpffinal] = zpkdata(Cpffinal);

%------------------------------------------
%Modal

[A8,B8,C8,D8] = linmod('ModelePasBakaSableLin');

A6 = A8([3,4,5,6,7,8],[3,4,5,6,7,8]);
B6 = B8([3,4,5,6,7,8],1);
C6 = eye(6);
D6 = [0,0,0,0,0,0]';

[V,D] = eig(A6);

polemodal = -1.3333 + 1.3983i;
K6 = place(A6,B6,[polemodal,conj(polemodal),3*polemodal,3*conj(polemodal),5*polemodal,5*conj(polemodal)]);
A6meilleur = A6-B6*K6;
%-1.3333 + 1.3983i

% [numfVa, denfVa] = ss2tf(A6meilleur,B6,C6,D6);
% FVa = tf(numfVa,denfVa);
% KpVa = 1.5;
% [KpVa, KiVa, KdVa, m, w0, dp] = utWang(FVa, ts, 5/100,KpVa);
% 
% FTBF_INVa = feedback(FVa,tf([Kd,0],1));
% FTBFVa = feedback(tf([Kp,Ki],[1,0])*FTBF_INVa,1);
% zerosFTBFVa = zero(FTBFVa);
% polesFTBFVa = pole(FTBFVa);
% 
% q0Va = real(prod(polesFTBFVa(1:7)))
% 
% 
% keVa = 1;
% z0Va = real(keVa*zerosFTBFVa(4))
% CpfVa = tf(-z0Va,[1,-z0Va])




%--------
%lqt

hTrimLF = 30*FL2M;
VaTrimLF = utEas2Tas(230*KTS2MS,30*FL2M);
[trimValLF, fval, exitflag] = utTrimLevelFlight(hTrimLF, VaTrimLF, aircraftChosen, km, ms);

alphaTrimLF = trimValLF(2);
thetaTrimLF = alphaTrimLF; %en palier alpha = theta
xe_mimo = [0, hTrimLF, VaTrimLF, alphaTrimLF, thetaTrimLF, 0];
PHRTrimLF = trimValLF(1);
dthrLF = trimValLF(3);
ue_mimo = [PHRTrimLF; dthrLF; 0];
utAcDynamicsFunction(xe,ue, aircraftChosen, km, ms); %y. h. v. alpha. theta. q. comme en pallier y a que y. qui est pas nul


xdot = utAcDynamicsFunction(xe_mimo,ue_mimo,aircraftChosen,km,ms);

%MIMO

[A_Mimo, B_Mimo, C_Mimo, D_Mimo] = linmod('acDynModel_ToLinearize', xe_mimo, ue_mimo);

A4_mimo = A_Mimo(iVa:iq, iVa:iq);
B4_mimo = B_Mimo(iVa:iq, ithr:idelevator); % pas besoin du phr en pallier
%la valeur en ligne 3 colonne 1 est tres petite. il faudra peut etre la
%mettre à 1.
C1 = [0,-1,1,0];
C2 = [1,0,0,0];
% decouplage

%------------- y1 --------------------
%y1 = C1*x

%y1_dot = C1*A4mimo*x+C1*B4_mimo*u
C1*B4_mimo; %nul (0.0021)
%y1_dot = C1*A4_mimo*x

%y1_2dot = C1*A4_mimo^2+C1*A4_mimo*B4_mimo*u
C1*A4_mimo*B4_mimo; %(0.08) on va dire non nul
% => ordre 2
ts_mimo = 2; %temps de reponse
m_mimo = 1; %réponse la plus rapide sans dépassement
w_mimo = 4.75/ts_mimo; 

%------------- y2 --------------------

%y2 = C2*x

%y2_dot = C2*A5*x + C2*B2*u
C2*B4_mimo; %non nul

% => ordre 1
tau_mimo = 20/3; %temps de reponse de 3tau = 20sec

%-------------------------------------

M=[C1*A4_mimo^2;C2*A4_mimo];
N=[C1*A4_mimo*B4_mimo;C2*B4_mimo];
rank(N); % =2 donc N est inversible



%u= inv(N)*([y1_2dot ; y2_dot]-M*x)


D_mimo=[w_mimo^2,0 ; 0,1/tau_mimo];
Mtot = M + [C1*(2*m_mimo*w_mimo*A4_mimo+w_mimo^2*eye(4)) ; (1/tau_mimo)*C2];


K_mimo = inv(N)*Mtot;
H_mimo = inv(N)*D_mimo;