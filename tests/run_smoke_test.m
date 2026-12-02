%% RUN_SMOKE_TEST Short regression test for fields and thermal wall BCs.

clear; clc;

testDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(testDir);
addpath(fullfile(rootDir,'src'));

cfg = defaultFlatPlateConfig();
assert(cfg.numerics.artificialDissipation == 0.0, ...
    'The Chapter 10 reference configuration must use the unfiltered update.');
cfg.grid.nx = 20;
cfg.grid.ny = 24;
cfg.numerics.cfl = 0.20;
cfg.numerics.maxIterations = 12;
cfg.numerics.minimumIterations = 12;
cfg.numerics.tolerance = 0.0;
cfg.numerics.displayEvery = 1000;
cfg.numerics.artificialDissipation = 0.001;
cfg.output.saveFigures = false;

iso = solveFlatPlateMacCormack(cfg,'isothermal');
adi = solveFlatPlateMacCormack(cfg,'adiabatic');

assert(all(isfinite(iso.state.rho(:))) && all(iso.state.rho(:) > 0.0));
assert(all(isfinite(adi.state.rho(:))) && all(adi.state.rho(:) > 0.0));
assert(all(isfinite(iso.state.T(:))) && all(iso.state.T(:) > 0.0));
assert(all(isfinite(adi.state.T(:))) && all(adi.state.T(:) > 0.0));

Tw = cfg.wall.isothermalTemperatureRatio*cfg.flow.temperature;
isothermalWallError = max(abs(iso.state.T(2:end,1)-Tw));
assert(isothermalWallError < 100.0*eps(Tw));

adiabaticGradient = (-3.0.*adi.state.T(2:end,1) + ...
    4.0.*adi.state.T(2:end,2)-adi.state.T(2:end,3))./(2.0*adi.dy);
adiabaticScale = max(max(abs(adi.state.T(:)))/adi.dy,1.0);
assert(max(abs(adiabaticGradient)) < 1.0e-10*adiabaticScale);

assert(numel(iso.maximumResidualHistory) == cfg.numerics.maxIterations);
assert(numel(adi.maximumResidualHistory) == cfg.numerics.maxIterations);

fprintf('Smoke test passed: finite fields and both thermal BCs are consistent.\n');
