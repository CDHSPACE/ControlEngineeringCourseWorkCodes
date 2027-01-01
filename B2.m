% B2 - Linear model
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

C = [1 0 0 0; 0 0 1 0];
t = (0:0.01:150)';
r = sin(w*t);
d1 = 0.5 - double(mod(t,50)>=25);
Y = cell(1,2); U = zeros(numel(t),2);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);

% First run without the disturbance, then add the square wave.
for k = 1:2
    dist = @(q) (k-1)*(0.5-double(mod(q,50)>=25));
    law = @(q,x) K*x + L*[dist(q);sin(w*q);w*cos(w*q)];
    rhs = @(q,x) A*x+B*(law(q,x)+dist(q));
    [~,X] = ode45(rhs,t,zeros(4,1),opts);
    Y{k} = X*C';
    U(:,k) = X*K' + [(k-1)*d1 r w*cos(w*t)]*L';
end

% Only the cart position needs to follow the reference.
e = Y{2}(:,1)-r;
fprintf('Peak |e| = %.8g m, max |e| after 10 s = %.8g m\n',max(abs(e)),max(abs(e(t>=10))));
fprintf('Max output differences (m, rad): %.3g, %.3g\n',max(abs(Y{2}-Y{1}),[],1));
fprintf('Max |u_with + d1 - u_without| = %.3g N\n',max(abs(U(:,2)+d1-U(:,1))));

% Fig. 1
figure('Color','w','Position',[100 60 940 940]);
tiledlayout(4,1,'TileSpacing','compact');
nexttile;
plot(t,Y{2}(:,1),'LineWidth',2);
hold on
plot(t,r,'--','LineWidth',1.2); legend('s','d_2','Location','northeastoutside');
ylabel('Position (m)');
xlim([0 150]);
grid on
nexttile;
plot(t,1000*Y{2}(:,2),'LineWidth',1.4);
ylabel('Angle (mrad)');
xlim([0 150]);
grid on
nexttile;
plot(t,U(:,2),'LineWidth',1.4);
hold on
plot(t,U(:,1),'--','LineWidth',1.2); legend('With disturbance','Without disturbance','Location','northeastoutside');
ylabel('Force (N)');
xlim([0 150]);
grid on
nexttile;
plot(t,1000*e,'LineWidth',1.5);
xlim([0 10]);
grid on
ylabel('Error (mm)');
xlabel('Time (s)');
title('Initial tracking error, first 10 s');
exportgraphics(gcf,'B2_MATLAB.png','Resolution',300);
