
% Incertezze multimetro
chi = 0.25/100;
dig = 1;

% Resistenza
R = 670.8;
dR = 0.01;
sR = sqrt( (chi*R)^2 + (dig*dR)^2 ) * (1/2.59);

% Capacità
C = 9.636e-3;
dC = 0.001e-3;
sC = sqrt( (chi*C)^2 + (dig*dC)^2 ) * (1/2.59);

% Induttanza
L = 32.65e-9;
dL = 0.01e-9;
sL = sqrt( (chi*L)^2 + (dig*dL)^2 ) * (1/2.59);

% Valore di Q della lorentziana
Qval = L/(R*R*C);

% Frequenza attesa per i test di consistenza
f_att = 1/(2*pi*sqrt(L*C));
sf_att = (sqrt(C^2*sL^2+L^2*sC^2))/(2*pi*sqrt(L^3*C^3));

% Valori di X (frequenza, Hz)
xdata = [4.0000	5.0000	6.0000	7.0000	8.0000	8.2500	8.5000	8.7000	8.8000	8.9000	9.0000	9.1000	9.2000	9.5000	9.7500	10.0000	11.0000	12.0000	13.0000	14.0000	15.0000	16.0000	17.0000	18.0000	19.0000	20.0000];
N = length(xdata);
dx = 0.0001*ones(1,N);
sx = dx/sqrt(3);
fx = 1e3;

% Valori di V (tensione, Volt)
Vr = [2.80	3.36	3.84	4.20	4.40	4.44	4.48	4.48	4.48	4.52	4.52	4.52	4.48	4.48	4.44	4.44	4.40	4.32	4.16	3.96	3.80	3.64	3.48	3.32	3.16	3.00];
V0 = 4.96*ones(1,N);
sV0 = 0.04/sqrt(3);
sVr = (0.04/sqrt(3))*ones(1,N);

% Pulsazione
w = 2*pi*xdata;
sw = 2*pi*sx;

% Rapporto Vr/V0
r = Vr./V0;
sr = r.*sqrt( (sVr./Vr).^2 + (sV0./V0).^2 );

%% Fit parabolico

%4:16 è l'infittimento

I = 4:16;
n = length(I);

W = diag(1./(sr(I).^2));

A = ones(n,3);
A(:,2) = w(I);
A(:,3) = w(I).^2;

Y = r(I)';

% Matrice degli errori e parametri
iE = A'*W*A;
E = inv(iE);
B = A'*W*Y;

T = iE\B;


%% Grafico

plot(w,r,"-o");
hold on

X = linspace(min(w),max(w));
P = T(1)+T(2)*X+T(3)*X.^2;

plot(X,P)


%% Valori
a = T(3);%/fx^2;
b = T(2);%/fx;
c = T(1);

figure()
X = linspace(min(fx*w),max(fx*w));
P = c+(b/fx)*X+(a/fx^2)*X.^2;
plot(fx*w,r,"-o");
hold on
plot(X,P)


f = -b/(4*pi*a);

p1 = (b*b*E(1,1)^2)/(4*a^4);
p2 = (E(2,2)^2)/(4*a^2);
p3 = -(b*E(1,2))/(2*a^3);

sf = sqrt(p1+p2+p3)/(2*pi);

%% Test di consistenza

K = abs(f-f_att/fx)/(sf^2+(sf_att/fx)^2);
