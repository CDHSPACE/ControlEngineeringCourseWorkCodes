% B4 - Change the reference frequency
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
out = fileparts(mfilename('fullpath'));
P=[B zeros(4,2)]; Ce=[1 0 0 0]; Q=[0 -1 0];
dist=@(t) 0.5-double(mod(t,50)>=25);

% Keep K and find a new L for each frequency.
for w = [1 10]
    S=[0 0 0;0 0 1;0 -w^2 0];
    h=-w^2/(9.81+w^2);
    Pi=[0 1 0;0 0 1;0 h 0;0 0 h];
    Gamma=[-1 -w^2 1]; L=Gamma-K*Pi;
    assert(norm(Pi*S-A*Pi-B*Gamma-P)+norm(Ce*Pi+Q)<1e-10)
    fprintf('w=%g, h=%.10g, L=%.10g %.10g %.10g\n',w,h,L)

    % Use 0 for the linear model and 1 for the nonlinear model.
    for nl = 0:1
        % Stop when the pendulum points down for the first time.
        opts=odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.05/w);
        if nl
            opts = odeset(opts,'Events',@down);
        end
        dt=0.01/w;
        if nl && w == 10
            dt = 0.0001;
        end

        % Compare the outputs with and without the disturbance.
        for on = [0 1]
            fun=@(t,x) dynamics(t,x,w,K,L,on*dist(t),nl);
            sol=ode45(fun,[0 150],zeros(4,1),opts);
            if on == 0
                base = sol;
            end
        end
        stop=min(sol.x(end),base.x(end));
        t=unique([0:dt:stop stop])';
        X=deval(sol,t)'; X0=deval(base,t)';
        r=sin(w*t); U=X*K'+[dist(t) r w*cos(w*t)]*L';
        U0=X0*K'+[zeros(size(t)) r w*cos(w*t)]*L';
        E=X(:,1)-r;
        fprintf('nl=%d end=%.9f, max output differences %.4g %.4g\n',nl,stop,max(abs(X(:,[1 3])-X0(:,[1 3])),[],1))
        if stop>40
            i=t>=40;
            fprintf('late max |e|, |angle|, |u|: %.9g %.9g %.9g\n',max(abs(E(i))),max(abs(X(i,3))),max(abs(U(i))))
        else
            fprintf('end s, angle, u: %.9g %.9g %.9g\n',X(end,1),X(end,3),U(end))
            test=ode45(fun,[0 150],zeros(4,1),odeset(opts,'RelTol',1e-12,'AbsTol',1e-14));
            fprintf('tighter tol event %.10f\n',test.x(end))
        end
        z(nl+1)=struct('t',t,'s',X(:,1),'r',r,'phi',X(:,3),'u',U,'u0',U0,'e',E);
    end

    % Figs. 3 and 4. The plots on the right use the nonlinear model.
    figure('Visible','off','Color','w','Position',[30 30 1150 880]);
    tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
    for j=1:2
        Z=z(j); t=Z.t;
        if w==1
            span=[0 35]; late=[40 60];
        elseif j==1
            % Zoom in to see the sine wave at 10 rad/s.
            span=[40 42]; late=[0 12];
        else
            span=[0 t(end)]; late=span;
        end
        names={'Linear','Nonlinear'};
        nexttile(j);
        plot(t,Z.s,'LineWidth',2);
        hold on;
        plot(t,Z.r,'--','LineWidth',1.4)
        title(sprintf('%s, \\omega = %g rad/s',names{j},w));
        ylabel('Position (m)');
        xlim(span);
        grid on
        legend('s','Reference','Location','best','Orientation','horizontal')
        nexttile(j+2);
        plot(t,Z.phi,'LineWidth',1.4);
        ylabel('Angle (rad)');
        xlim(span);
        grid on
        nexttile(j+4);
        plot(t,Z.u,'LineWidth',1.4);
        hold on;
        plot(t,Z.u0,'--','LineWidth',1.2);
        ylabel('Force (N)');
        xlim(span);
        grid on;
        legend('With d_1','Without d_1','Location','best','Orientation','horizontal')
        nexttile(j+6);
        plot(t,Z.e,'LineWidth',1.5);
        ylabel('Error (m)');
        xlabel('Time (s)');
        xlim(late);
        grid on
        if w==1 && j==1, ylim([-1 1]*1e-8); end
    end
    exportgraphics(gcf,fullfile(out,sprintf('B4_w%d.png',w)),'Resolution',300)
end

function dx=dynamics(t,x,w,K,L,d,nl)
u=K*x+L*[d;sin(w*t);w*cos(w*t)];
a=u+d-x(2);
if nl
    b = 9.81*sin(x(3)) - a*cos(x(3));
else
    b = 9.81*x(3) - a;
end
dx=[x(2);a;x(4);b];
end

function [v,terminal,direction]=down(~,x)
v=pi-abs(x(3)); terminal=1; direction=-1;
end

