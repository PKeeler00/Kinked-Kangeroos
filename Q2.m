function Q2
% Moving kink: compare the numerical profile with the exact solution.
L = 40;
T = 40;
x0 = -5;
v = 0.3;
dx = 0.05;
dt = 0.02;
t = 0:0.4:T;
gamma = 1/sqrt(1-v^2);

[x,U] = solveKink(L,x0,v,dx,dt,t);
xc = x0 + v*t;
exact = tanh(gamma*(x-xc));
rawError = max(abs(U-exact),[],1);

% Interpolate the zero of the numerical field at each saved time.
centre = zeros(size(t));
for n = 1:numel(t)
    u = U(:,n);
    j = find(u(1:end-1) <= 0 & u(2:end) > 0,1);
    centre(n) = x(j) - u(j)*(x(j+1)-x(j))/(u(j+1)-u(j));
end
aligned = tanh(gamma*(x-centre));
alignedError = max(abs(U-aligned),[],1);
lag = xc(end)-centre(end);
[~,mid] = min(abs(t-T/2));
firstHalf = (centre(mid)-centre(1))/t(mid);
secondHalf = (centre(end)-centre(mid))/(T-t(mid));

% Compare the two grids at their common nodes at the final time.
[xf,Uf] = solveKink(L,x0,v,dx/2,dt/2,[0,T]);
fineError = max(abs(Uf(:,end)-tanh(gamma*(xf-xc(end)))));
d = max(abs(U(:,end)-Uf(1:2:end,end)));
estimate = 4*d/3;

fprintf('Centre at T = %g: %.9f (exact %.2f)\n',T,centre(end),xc(end));
fprintf('Mean speed: %.9f\n',(centre(end)-centre(1))/T);
fprintf('Mean velocity [0,%g]: %.9f\n',t(mid),firstHalf);
fprintf('Mean velocity [%g,%g]: %.9f\n',t(mid),T,secondHalf);
fprintf('Centre lag: %.9g, gamma times lag: %.9g\n',lag,gamma*lag);
fprintf('Maximum error before alignment: %.9g\n',rawError(end));
fprintf('Maximum error after alignment: %.9g (%.1f%% reduction)\n', ...
    alignedError(end),100*(1-alignedError(end)/rawError(end)));
fprintf('Maximum aligned error over all sampled times: %.9g\n',max(alignedError));
fprintf('Fine-grid maximum error: %.9g\n',fineError);
fprintf('Grid refinement error ratio: %.4f\n',rawError(end)/fineError);
fprintf('Maximum common-node difference: %.9g\n',d);
fprintf('Coarse error estimate 4d/3: %.9g (relative difference %.3f%%)\n', ...
    estimate,100*abs(estimate-rawError(end))/rawError(end));
drawMoving(x,t,xc,exact,U,rawError,alignedError);
end

function [x,U] = solveKink(L,x0,v,dx,dt,t)
x = linspace(-L,L,round(2*L/dx)+1)';
gamma = 1/sqrt(1-v^2);
z = gamma*(x-x0);
previous = tanh(z);
velocity = -v*gamma*sech(z).^2;
previous([1,end]) = [-1;1];
velocity([1,end]) = 0;

% Taylor first step, then centred time differences with fixed boundaries.
current = previous + dt*velocity + 0.5*dt^2*acceleration(previous,dx);
steps = round(t/dt);
U = zeros(numel(x),numel(t));
U(:,1) = previous;
nextSave = 2;
for n = 1:steps(end)-1
    if n == steps(nextSave)
        U(:,nextSave) = current;
        nextSave = nextSave+1;
    end
    next = 2*current - previous + dt^2*acceleration(current,dx);
    previous = current;
    current = next;
end
U(:,end) = current;
end

function a = acceleration(u,dx)
a = zeros(size(u));
a(2:end-1) = (u(3:end)-2*u(2:end-1)+u(1:end-2))/dx^2 ...
    + 2*u(2:end-1).*(1-u(2:end-1).^2);
end

function drawMoving(x,t,xc,exact,U,rawError,alignedError)
blue = [0,114,178]/255;
orange = [213,94,0]/255;
ink = [36,40,47]/255;
axisInk = [73,77,82]/255;
guide = [207,211,214]/255;
profileColours = [blue; orange; ink];
width = 488;
height = 180;
fig = figure('Visible','off','Color','w','Units','points', ...
    'Position',[40 40 width height],'InvertHardcopy','off');
cleanup = onCleanup(@() close(fig));
ax = axes(fig,'Units','points','Position',[32 37 208 113]);
bx = axes(fig,'Units','points','Position',[286 37 162 113]);
set([ax bx],'Box','off','TickDir','out','TickLength',[0.018 0.018], ...
    'LineWidth',0.60,'FontName','Times','FontSize',9.3,'Color','w', ...
    'XColor',axisInk,'YColor',axisInk,'Layer','top');

% (a) Exact and numerical profiles
hold(ax,'on');
plot(ax,[-12,14],[0,0],'-','Color',guide,'LineWidth',0.55);
times = [0,20,40];
markers = {'o','s','^'};
for j = 1:numel(times)
    [distance,n] = min(abs(t-times(j)));
    assert(distance < 1e-10, 'Requested profile time is missing.');
    colour = profileColours(j,:);
    plot(ax,x,exact(:,n),'-','Color',colour,'LineWidth',1.30);
    [~,centreIndex] = min(abs(x-xc(n)));
    sampled = centreIndex + (-48:16:48);
    plot(ax,x(sampled),U(sampled,n),'LineStyle','none', ...
        'Marker',markers{j},'MarkerSize',4.4,'MarkerEdgeColor',colour, ...
        'MarkerFaceColor','white','LineWidth',0.86);
    text(ax,xc(n)-1.0,0.48,sprintf('$t=%d$',times(j)),'Interpreter','latex', ...
        'Color',colour,'FontSize',9.8,'HorizontalAlignment','right');
end
set(ax,'XLim',[-12 14],'YLim',[-1.16 1.16],'XTick',-10:5:10,'YTick',[-1 0 1]);
xlabel(ax,'$x$','Interpreter','latex','FontSize',11,'Color',ink);
ylabel(ax,'$\phi(x,t)$','Interpreter','latex','FontSize',11,'Color',ink);
title(ax,'(a)   Moving kink','FontName','Times','FontWeight','normal', ...
    'FontSize',10.8,'Color',ink,'Units','normalized','Position',[0 1.08 0], ...
    'HorizontalAlignment','left');

% (b) Maximum error before and after alignment
hold(bx,'on');
plot(bx,t,1e3*rawError,'-','Color',ink,'LineWidth',1.40);
plot(bx,t,1e3*alignedError,'--','Color',orange,'LineWidth',1.25);
plot(bx,t(end),1e3*rawError(end),'o','MarkerSize',3.8, ...
    'MarkerFaceColor',ink,'MarkerEdgeColor',ink);
plot(bx,t(end),1e3*alignedError(end),'s','MarkerSize',4.2, ...
    'MarkerFaceColor','w','MarkerEdgeColor',orange,'LineWidth',0.9);
set(bx,'XLim',[0 40.85],'YLim',[0 3.78],'XTick',0:10:40,'YTick',0:3);
labelX = 41.9;
text(bx,labelX,1e3*rawError(end),{'Before',sprintf('%.2f',1e3*rawError(end))}, ...
    'Color',ink,'FontName','Times','FontSize',9.1,'Clipping','off', ...
    'HorizontalAlignment','left','VerticalAlignment','middle');
text(bx,labelX,1e3*alignedError(end),{'After',sprintf('%.3f',1e3*alignedError(end))}, ...
    'Color',orange,'FontName','Times','FontSize',9.1,'Clipping','off', ...
    'HorizontalAlignment','left','VerticalAlignment','middle');
xlabel(bx,'$t$','Interpreter','latex','FontSize',11,'Color',ink);
ylabel(bx,'Error $(\times 10^{-3})$','Interpreter','latex','FontSize',10,'Color',ink);
title(bx,'(b)   Maximum absolute error','FontName','Times','FontWeight','normal', ...
    'FontSize',10.8,'Color',ink,'Units','normalized','Position',[0 1.08 0], ...
    'HorizontalAlignment','left');

set(fig,'PaperUnits','points','PaperSize',[width height], ...
    'PaperPosition',[0 0 width height],'PaperPositionMode','manual');
drawnow;
print(fig,'Q2.pdf','-dpdf','-painters');
end
