function cfg = defaultFlatPlateConfig()
%DEFAULTFLATPLATECONFIG Reference configuration for Anderson Chapter 10.

cfg.grid.nx = 70;
cfg.grid.ny = 70;

cfg.geometry.length = 1.0e-5;       % Plate length [m]
cfg.geometry.verticalExtentFactor = 5.0;

cfg.flow.Mach = 4.0;
cfg.flow.temperature = 288.16;      % [K]
cfg.flow.pressure = 101325.0;       % [Pa]

cfg.gas.gamma = 1.4;
cfg.gas.R = 287.0;                  % [J/(kg K)]
cfg.gas.Pr = 0.71;
cfg.gas.muReference = 1.7894e-5;   % [Pa s]
cfg.gas.temperatureReference = 288.16;
cfg.gas.sutherlandConstant = 110.0; % [K]

cfg.wall.isothermalTemperatureRatio = 1.0;
cfg.wall.adiabaticOrder = 2;        % 1: Tw=T2, 2: one-sided dT/dy=0

cfg.numerics.cfl = 0.50;
cfg.numerics.maxIterations = 20000;
cfg.numerics.minimumIterations = 500;
cfg.numerics.tolerance = 1.0e-6;
cfg.numerics.maxStepRetries = 10;
cfg.numerics.retryFactor = 0.5;
% Anderson's Chapter 10 MacCormack update has no added smoothing.  A
% Laplacian filter can be enabled experimentally, but applying it to the
% conservative state introduces a numerical boundary mass flux and can
% therefore spoil the physical inlet/outlet mass-balance check.
cfg.numerics.artificialDissipation = 0.0;
cfg.numerics.displayEvery = 250;

cfg.validation.minimumDensityRatio = 1.0e-8;
cfg.validation.minimumTemperature = 1.0; % [K], validity test only
cfg.validation.maxMassErrorPercent = 1.0;

cfg.output.directory = fullfile(pwd,'results');
cfg.output.saveFigures = true;
cfg.output.figureVisible = 'on';
cfg.output.figureResolution = 200;
end
