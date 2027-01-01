% B1 - Full information control
clear
clc
close all

% The states are s, ds/dt, phi and dphi/dt.
A = [0  1  0     0;
     0 -1  0     0;
     0  0  0     1;
     0  1  9.81  0];
B = [0; 1; 0; -1];

% We use A + B*K, so we need a minus sign here.
poles = [-1 -2 -3 -4];
K = -place(A,B,poles);
% Use the result of the FBI equations in B1.
w = 0.1;
h = -w^2/(9.81 + w^2);
Pi = [0 1 0;
      0 0 1;
      0 h 0;
      0 0 h];
Gamma = [-1 -w^2 1];
L = Gamma - K*Pi;

% Check the two FBI equations.
S = [0 0 0; 0 0 1; 0 -w^2 0];
P = [B zeros(4,2)];
Ce = [1 0 0 0];
Q = [0 -1 0];

disp('Pi and Gamma')
disp(Pi)
disp(Gamma)
disp('K and L')
disp(K)
disp(L)
disp('Closed-loop poles')
disp(eig(A+B*K))
disp('Both values should be close to zero')
disp(norm(Pi*S - A*Pi - B*Gamma - P))
disp(norm(Ce*Pi + Q))

% The square wave changes sign every 25 seconds.
d1 = @(t) 0.5 - double(mod(t,50) >= 25);
d = @(t) [d1(t); sin(w*t); w*cos(w*t)];
u = @(t,x) K*x + L*d(t);
disp('Control input at t = 0')
disp(u(0,zeros(4,1)))
