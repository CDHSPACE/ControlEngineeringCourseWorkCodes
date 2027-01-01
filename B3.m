% B3 - Nonlinear model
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

t = (0:0.01:150)';
r = sin(w*t);
d1 = 0.5 - double(mod(t,50)>=25);

% Run the nonlinear model with and without the disturbance.
% In runs 3 and 4 we use a smaller tolerance to compare the two models.
for k=1:4
    on=double(k~=1);
    tol=1e-10;
    if k >= 3
        tol = 1e-12;
    end
    opts=odeset('RelTol',tol,'AbsTol',tol/100,'MaxStep',0.05);
    [~,X]=ode45(@(q,x) model(q,x,K,L,w,on,k==4),t,zeros(4,1),opts);
    y{k}=X(:,[1 3]);
    u(:,k)=X*K'+[on*d1 r w*cos(w*t)]*L';
    e(:,k)=X(:,1)-r;
end

% Check the error after 40 seconds.
ss = t >= 40;
fprintf('Peak errors, 40-150 s (m): %.10g %.10g %.10g %.10g\n',max(abs(e(ss,:)),[],1))
fprintf('Max disturbance differences (m, rad): %.5g %.5g\n',max(abs(y{2}-y{1}),[],1))
fprintf('Control cancellation residual (N): %.5g\n',max(abs(u(:,2)+d1-u(:,1))))
fprintf('Nonlinear peak (m), late angle peak (rad), accuracy check (m): %.9g %.9g %.9g\n',max(abs(e(:,3))),max(abs(y{3}(ss,2))),max(abs(e(ss,3)-e(ss,2))))

% Fig. 2. The last plot shows the error in nm.
figure('Color','w','Position',[80 60 930 930],'Visible','off');
tiledlayout(4,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(t,y{3}(:,1),'LineWidth',2.2);
hold on
plot(t,r,'--','LineWidth',1.4); legend('s','d_2','Location','northeastoutside');
ylabel('Position (m)');
ylim([-1.15 1.15]);
xlim([0 150]);
xticks(0:25:150);
grid on
nexttile;
plot(t,1000*y{3}(:,2),'LineWidth',1.5);
ylabel('Angle (mrad)');
xlim([0 150]);
xticks(0:25:150);
grid on
nexttile;
plot(t,u(:,3),'LineWidth',1.5);
hold on
plot(t,u(:,1),'--','LineWidth',1.4); legend('With disturbance','Without disturbance','Location','northeastoutside');
ylabel('Force (N)');
xlim([0 150]);
xticks(0:25:150);
grid on
nexttile;
plot(t(ss),1e9*e(ss,3),'LineWidth',1.6);
hold on
plot(t(ss),1e9*e(ss,4),'--','LineWidth',1.4); legend('Nonlinear','Linear','Location','northeastoutside');
ylabel('Error (nm)');
xlabel('Time (s)');
xlim([40 150]);
grid on
exportgraphics(gcf,fullfile(fileparts(mfilename('fullpath')),'B3_MATLAB.png'),'Resolution',300)

function dx=model(t,x,K,L,w,on,linear)
d=on*(0.5-double(mod(t,50)>=25));
u=K*x+L*[d;sin(w*t);w*cos(w*t)];
% a is the acceleration of the cart.
a = u + d - x(2);
if linear
    b=9.81*x(3)-a;
else
    b=9.81*sin(x(3))-a*cos(x(3));
end
dx=[x(2);a;x(4);b];
end

