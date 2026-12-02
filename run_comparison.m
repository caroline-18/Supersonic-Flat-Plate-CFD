%% RUN_COMPARISON Compare isothermal and adiabatic flat-plate wall BCs.
% This script reproduces the Chapter 10 comparison workflow using one shared
% MacCormack solver. Generated files are written beneath results/.

clear; clc; close all;

rootDir = fileparts(mfilename('fullpath'));
addpath(fullfile(rootDir,'src'));

cfg = defaultFlatPlateConfig();
cfg.output.directory = fullfile(rootDir,'results');

fprintf('\nAnderson Chapter 10: Mach-%.1f supersonic flat-plate flow\n', ...
    cfg.flow.Mach);
fprintf('Grid: %d x %d | CFL: %.2f | L: %.3e m\n\n', ...
    cfg.grid.nx,cfg.grid.ny,cfg.numerics.cfl,cfg.geometry.length);

fprintf('Solving isothermal wall (Tw/Tinf = %.2f)...\n', ...
    cfg.wall.isothermalTemperatureRatio);
isothermal = solveFlatPlateMacCormack(cfg,'isothermal');

fprintf('\nSolving adiabatic wall (dT/dy = 0, order %d)...\n', ...
    cfg.wall.adiabaticOrder);
adiabatic = solveFlatPlateMacCormack(cfg,'adiabatic');

if ~exist(cfg.output.directory,'dir')
    mkdir(cfg.output.directory);
end

save(fullfile(cfg.output.directory,'comparison_results.mat'), ...
    'isothermal','adiabatic','cfg');

fprintf('\n%-18s %12s %12s\n','Metric','Isothermal','Adiabatic');
fprintf('%s\n',repmat('-',1,44));
fprintf('%-18s %12d %12d\n','Iterations', ...
    isothermal.iterations,adiabatic.iterations);
fprintf('%-18s %12.3e %12.3e\n','Final residual', ...
    isothermal.finalResidual,adiabatic.finalResidual);
fprintf('%-18s %12.4f %12.4f\n','Mass error (%)', ...
    isothermal.massErrorPercent,adiabatic.massErrorPercent);
fprintf('%-18s %12.4f %12.4f\n','Max Tw/Tinf', ...
    max(isothermal.state.T(:,1))/isothermal.freestream.T, ...
    max(adiabatic.state.T(:,1))/adiabatic.freestream.T);
fprintf('%-18s %12.4e %12.4e\n','Max |qw| (W/m2)', ...
    max(abs(isothermal.wallHeatFlux(2:end))), ...
    max(abs(adiabatic.wallHeatFlux(2:end))));
fprintf('%-18s %12d %12d\n','Rejected steps', ...
    isothermal.rejectedSteps,adiabatic.rejectedSteps);
fprintf('%-18s %12d %12d\n','BC fallbacks', ...
    isothermal.boundaryFallbacks,adiabatic.boundaryFallbacks);

if ~isothermal.converged || ~adiabatic.converged
    warning('At least one case reached maxIterations before the tolerance.');
end
if isothermal.massErrorPercent > cfg.validation.maxMassErrorPercent || ...
        adiabatic.massErrorPercent > cfg.validation.maxMassErrorPercent
    if cfg.numerics.artificialDissipation > 0.0
        causeHint = sprintf([' The enabled Laplacian filter (epsilon = %.3g) ' ...
            'can introduce numerical mass flux at the boundaries.'], ...
            cfg.numerics.artificialDissipation);
    elseif ~isothermal.converged || ~adiabatic.converged
        causeHint = ' At least one solution has not converged.';
    else
        causeHint = [' Refine the grid or reduce the convergence tolerance ' ...
            'before accepting the result.'];
    end
    warning('FlatPlate:MassBalance', ...
        ['Mass-balance limit %.3f%% exceeded: isothermal %.3f%%, ' ...
        'adiabatic %.3f%%.%s'],cfg.validation.maxMassErrorPercent, ...
        isothermal.massErrorPercent,adiabatic.massErrorPercent,causeHint);
end

plotComparisonResults(isothermal,adiabatic,cfg);

fprintf('\nResults written to:\n  %s\n\n',cfg.output.directory);
