clear
format long
figure(1)
set(gcf,'position',[700 200 400 700])

global dn ds beta chi0 alpha0 eta gamma kappa pchi palpha x y 

dn = 0.01;
ds = 1.0;
beta = 0.0001;

chi0 = 0.1;
pchi = 1.0;

gamma = 0.0;
kappa = 1.0;

alpha0 = 1.0;
palpha = 1.0;

eta = 1.0;

carryon = true;
resume  = 0;

if (resume == 0)

% set the domain lengths and discretisation
rp(1) = 10.0;
rp(2) = 1.0;

ip(1) = 200;
ip(2) = 50;

rp(3) = rp(1)/ip(1);
rp(4) = rp(2)/ip(2);

x = [((1:ip(1))-0.5)*rp(3)];
y = [((1:ip(2))-0.5)*rp(4)];

% set the total simulation time and the interval at which data is
% outputted to screen (in minutes).

tend =   100.0
tsave =    5.0;
tsaveint = tsave;
tint = tsaveint/10;
t0 = 0.0;

% parameter inputs for the reaction diffusion system.

% set the accuracy for the time integration
options = odeset('RelTol',1e-7,'AbsTol',1e-7,'refine',1);

% set the initial conditions
u = zeros(ip(1),ip(2)+1);


u0 = u;

u0(1:ip(1),1:ip(2)) = ones(ip(1),ip(2));
u0(1:ip(1),ip(2)+1) = (alpha0/eta)*(1.0+0.2*(rand(ip(1),1)-0.5));

usave(:,:,1) = u0;

end

if (resume == 1)
    
load temp.mat
 
end
    
clf
subplot('position',[0.1 0.575 0.85 0.375])
pcolor(x,y,u0(1:ip(1),1:ip(2))'),colormap turbo,shading interp,colorbar('east')
c.Label.String = 'n(x,y)';
xlabel('x'),ylabel('y')
axis([floor(min(x)) ceil(max(x)) floor(min(y)) ceil(max(y))])
title(['n(x,y) at t = ' num2str(t0)])

subplot('position',[0.1 0.3 0.85 0.16])
sumy = rp(4)*sum(u0(1:ip(1),1:ip(2)),2);
plot(x,sumy)
title(['\rho(x) at t = ' num2str(t0)])
xlabel('x')

subplot('position',[0.1 0.05 0.85 0.16])
plot(x,u0(1:ip(1),ip(2)+1))
title(['S(x) at t = ' num2str(t0)])
xlabel('x')

pause(0.1)


% start the integration loop

while (t0 < (tend-1.0e-6) & carryon)
    
    [t,u]=ode45(@(t,u) oderhsepsilon(t,u,rp,ip),[0 tint],u0,options); 
    u0 = reshape(u(end,:),ip(1),ip(2)+1);  
    t0 = t0+tint;
    
    fprintf('Time %8.4f \n',t0)
    
    if (t0 >= tsave-1e-6)
        usave(:,:,end+1) = u0;

        clf
        subplot('position',[0.1 0.575 0.85 0.375])
        pcolor(x,y,u0(1:ip(1),1:ip(2))'),colormap turbo,shading interp,colorbar('east')
        c.Label.String = 'n(x,y)';
        xlabel('x'),ylabel('y')
        axis([floor(min(x)) ceil(max(x)) floor(min(y)) ceil(max(y))])
        title(['n(x,y) at t = ' num2str(t0)])

        subplot('position',[0.1 0.3 0.85 0.16])
        sumy = rp(4)*sum(u0(1:ip(1),1:ip(2)),2);
        plot(x,sumy)
        title(['\rho(x) at t = ' num2str(t0)])
        xlabel('x')

        subplot('position',[0.1 0.05 0.85 0.16])
        plot(x,u0(1:ip(1),ip(2)+1))
        title(['S(x) at t = ' num2str(t0)])
        xlabel('x') 

        tsave = tsave+tsaveint;
        clear u t
        save temp.mat
    end

    pause(0.1)
     
end

save FinalData.mat