function plotComparisonResults(isothermal,adiabatic,cfg)
%PLOTCOMPARISONRESULTS Plot and optionally save the two wall-BC solutions.

blue = [0.0000 0.4470 0.7410];
orange = [0.8500 0.3250 0.0980];
lineWidth = 1.8;

figureDirectory = fullfile(cfg.output.directory,'figures');
if cfg.output.saveFigures && ~exist(figureDirectory,'dir')
    mkdir(figureDirectory);
end

% Residual comparison.
fig = figure('Color','w','Visible',cfg.output.figureVisible);
semilogy(isothermal.maximumResidualHistory,'Color',blue, ...
    'LineWidth',lineWidth); hold on;
semilogy(adiabatic.maximumResidualHistory,'Color',orange, ...
    'LineWidth',lineWidth);
xlabel('Iteration'); ylabel('Maximum normalized state change');
title('MacCormack convergence history');
legend('Isothermal wall','Adiabatic wall','Location','northeast');
grid on; box on;
saveIfRequested(fig,figureDirectory,'01_convergence.png',cfg);

% Anderson-style surface and trailing-edge profiles.
fig = figure('Color','w','Visible',cfg.output.figureVisible, ...
    'Position',[100 100 1050 760]);

subplot(2,2,1);
plot(isothermal.x/isothermal.x(end), ...
    isothermal.state.p(:,1)/isothermal.freestream.p, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.x/adiabatic.x(end), ...
    adiabatic.state.p(:,1)/adiabatic.freestream.p, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('x/L'); ylabel('p_w/p_\infty');
title('Surface pressure'); grid on; box on;
legend('Isothermal','Adiabatic','Location','best');

subplot(2,2,2);
plot(isothermal.state.p(end,:)/isothermal.freestream.p,isothermal.yBar, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.state.p(end,:)/adiabatic.freestream.p,adiabatic.yBar, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('p/p_\infty'); ylabel('(y/x)Re_x^{1/2}');
title('Trailing-edge pressure'); grid on; box on;

subplot(2,2,3);
plot(isothermal.state.T(end,:)/isothermal.freestream.T,isothermal.yBar, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.state.T(end,:)/adiabatic.freestream.T,adiabatic.yBar, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('T/T_\infty'); ylabel('(y/x)Re_x^{1/2}');
title('Trailing-edge temperature'); grid on; box on;

subplot(2,2,4);
plot(isothermal.state.u(end,:)/isothermal.freestream.u,isothermal.yBar, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.state.u(end,:)/adiabatic.freestream.u,adiabatic.yBar, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('u/u_\infty'); ylabel('(y/x)Re_x^{1/2}');
title('Trailing-edge streamwise velocity'); grid on; box on;
saveIfRequested(fig,figureDirectory,'02_anderson_profiles.png',cfg);

% Derived wall and Mach comparisons.
fig = figure('Color','w','Visible',cfg.output.figureVisible, ...
    'Position',[120 120 1050 760]);

subplot(2,2,1);
plot(isothermal.Mach(end,:),isothermal.yBar,'Color',blue, ...
    'LineWidth',lineWidth); hold on;
plot(adiabatic.Mach(end,:),adiabatic.yBar,'Color',orange, ...
    'LineWidth',lineWidth);
xlabel('Local Mach number'); ylabel('(y/x)Re_x^{1/2}');
title('Trailing-edge Mach profile'); grid on; box on;
legend('Isothermal','Adiabatic','Location','best');

subplot(2,2,2);
plot(isothermal.x/isothermal.x(end), ...
    isothermal.state.T(:,1)/isothermal.freestream.T, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.x/adiabatic.x(end), ...
    adiabatic.state.T(:,1)/adiabatic.freestream.T, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('x/L'); ylabel('T_w/T_\infty');
title('Wall temperature'); grid on; box on;

subplot(2,2,3);
plot(isothermal.x/isothermal.x(end),isothermal.wallHeatFlux, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.x/adiabatic.x(end),adiabatic.wallHeatFlux, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('x/L'); ylabel('q_w [W/m^2]');
title('Wall heat flux'); grid on; box on;

subplot(2,2,4);
plot(isothermal.x/isothermal.x(end),isothermal.skinFrictionCoefficient, ...
    'Color',blue,'LineWidth',lineWidth); hold on;
plot(adiabatic.x/adiabatic.x(end),adiabatic.skinFrictionCoefficient, ...
    'Color',orange,'LineWidth',lineWidth);
xlabel('x/L'); ylabel('C_f');
title('Local skin-friction coefficient'); grid on; box on;
saveIfRequested(fig,figureDirectory,'03_wall_quantities.png',cfg);

% Mach and temperature fields.
[X,Yiso] = meshgrid(isothermal.x/isothermal.x(end),isothermal.yBar);
[~,Yadi] = meshgrid(adiabatic.x/adiabatic.x(end),adiabatic.yBar);

fig = figure('Color','w','Visible',cfg.output.figureVisible, ...
    'Position',[140 140 1100 760]);

subplot(2,2,1);
contourf(X,Yiso,isothermal.Mach',40,'LineStyle','none');
xlabel('x/L'); ylabel('(y/L)Re_L^{1/2}');
title('Mach - isothermal wall'); colorbar; colormap(jet); box on;

subplot(2,2,2);
contourf(X,Yadi,adiabatic.Mach',40,'LineStyle','none');
xlabel('x/L'); ylabel('(y/L)Re_L^{1/2}');
title('Mach - adiabatic wall'); colorbar; colormap(jet); box on;

subplot(2,2,3);
contourf(X,Yiso,(isothermal.state.T/isothermal.freestream.T)', ...
    40,'LineStyle','none');
xlabel('x/L'); ylabel('(y/L)Re_L^{1/2}');
title('T/T_\infty - isothermal wall'); colorbar; colormap(jet); box on;

subplot(2,2,4);
contourf(X,Yadi,(adiabatic.state.T/adiabatic.freestream.T)', ...
    40,'LineStyle','none');
xlabel('x/L'); ylabel('(y/L)Re_L^{1/2}');
title('T/T_\infty - adiabatic wall'); colorbar; colormap(jet); box on;
saveIfRequested(fig,figureDirectory,'04_flow_fields.png',cfg);
end

function saveIfRequested(fig,directory,fileName,cfg)
if ~cfg.output.saveFigures
    return;
end
filePath = fullfile(directory,fileName);
if exist('exportgraphics','file') == 2
    exportgraphics(fig,filePath,'Resolution',cfg.output.figureResolution);
else
    print(fig,filePath,'-dpng',sprintf('-r%d',cfg.output.figureResolution));
end
end
