function solution = solveFlatPlateMacCormack(cfg,wallType)
%SOLVEFLATPLATEMACCORMACK Solve one Chapter 10 wall-temperature condition.

wallType = validatestring(wallType,{'isothermal','adiabatic'});
validateConfiguration(cfg);

gas = cfg.gas;
cv = gas.R/(gas.gamma-1.0);
cp = gas.gamma*cv;

freestream.T = cfg.flow.temperature;
freestream.p = cfg.flow.pressure;
freestream.a = sqrt(gas.gamma*gas.R*freestream.T);
freestream.u = cfg.flow.Mach*freestream.a;
freestream.v = 0.0;
freestream.rho = freestream.p/(gas.R*freestream.T);
freestream.e = cv*freestream.T;
freestream.mu = gas.muReference.* ...
    (freestream.T/gas.temperatureReference)^1.5.* ...
    (gas.temperatureReference+gas.sutherlandConstant)./ ...
    (freestream.T+gas.sutherlandConstant);
freestream.k = freestream.mu*cp/gas.Pr;

L = cfg.geometry.length;
ReL = freestream.rho*freestream.u*L/freestream.mu;
deltaEstimate = 5.0*L/sqrt(ReL);
verticalExtent = cfg.geometry.verticalExtentFactor*deltaEstimate;

x = linspace(0.0,L,cfg.grid.nx);
y = linspace(0.0,verticalExtent,cfg.grid.ny);
dx = x(2)-x(1);
dy = y(2)-y(1);

P.rho = freestream.rho.*ones(cfg.grid.nx,cfg.grid.ny);
P.u = freestream.u.*ones(cfg.grid.nx,cfg.grid.ny);
P.v = zeros(cfg.grid.nx,cfg.grid.ny);
P.p = freestream.p.*ones(cfg.grid.nx,cfg.grid.ny);
P.T = freestream.T.*ones(cfg.grid.nx,cfg.grid.ny);
P.mu = freestream.mu.*ones(cfg.grid.nx,cfg.grid.ny);
P.k = freestream.k.*ones(cfg.grid.nx,cfg.grid.ny);

[P,bcStats] = applyBoundaryConditions(P,cfg,wallType,freestream);
boundaryFallbacks = bcStats.fallbacks;
U = primitiveToConservative(P,gas);

maxIterations = cfg.numerics.maxIterations;
residualHistory = NaN(maxIterations,4);
maximumResidualHistory = NaN(maxIterations,1);
timeStepHistory = NaN(maxIterations,1);
rejectedSteps = 0;
converged = false;

ix = 2:cfg.grid.nx-1;
jy = 2:cfg.grid.ny-1;
referenceEnergy = freestream.rho.* ...
    (freestream.e+0.5*freestream.u^2);
scales = [freestream.rho,freestream.rho*freestream.u, ...
    freestream.rho*freestream.u,referenceEnergy];

for iteration = 1:maxIterations
    baseDt = stableTimeStep(P,gas,dx,dy,cfg.numerics.cfl);
    [E,F] = computeFluxes(P,gas,dx,dy,'forward');
    accepted = false;
    lastDiagnostic.minRho = NaN;
    lastDiagnostic.minT = NaN;
    lastDiagnostic.minP = NaN;

    for retry = 0:cfg.numerics.maxStepRetries
        dt = baseDt*cfg.numerics.retryFactor^retry;
        attemptFallbacks = 0;

        % Predictor: forward outer flux differences.
        Up = U;
        for component = 1:4
            Up(ix,jy,component) = U(ix,jy,component) - ...
                (dt/dx).*(E(ix+1,jy,component)-E(ix,jy,component)) - ...
                (dt/dy).*(F(ix,jy+1,component)-F(ix,jy,component));
        end

        [Pp,predictorValid,lastDiagnostic] = conservativeToPrimitive( ...
            Up,gas,freestream.rho,cfg.validation);
        if ~predictorValid
            rejectedSteps = rejectedSteps + 1;
            continue;
        end
        [Pp,bcStats] = applyBoundaryConditions(Pp,cfg,wallType,freestream);
        attemptFallbacks = attemptFallbacks + bcStats.fallbacks;
        Up = primitiveToConservative(Pp,gas);

        % Corrector: backward outer flux differences of the predicted state.
        [Ep,Fp] = computeFluxes(Pp,gas,dx,dy,'backward');
        Unew = U;
        for component = 1:4
            Unew(ix,jy,component) = 0.5.*( ...
                U(ix,jy,component)+Up(ix,jy,component) - ...
                (dt/dx).*(Ep(ix,jy,component)-Ep(ix-1,jy,component)) - ...
                (dt/dy).*(Fp(ix,jy,component)-Fp(ix,jy-1,component)));
        end

        epsilon = cfg.numerics.artificialDissipation;
        if epsilon > 0.0
            for component = 1:4
                laplacianFilter = ...
                    U(ix+1,jy,component)-2.0.*U(ix,jy,component)+U(ix-1,jy,component) + ...
                    U(ix,jy+1,component)-2.0.*U(ix,jy,component)+U(ix,jy-1,component);
                Unew(ix,jy,component) = Unew(ix,jy,component) + ...
                    epsilon.*laplacianFilter;
            end
        end

        [Pnew,correctorValid,lastDiagnostic] = conservativeToPrimitive( ...
            Unew,gas,freestream.rho,cfg.validation);
        if ~correctorValid
            rejectedSteps = rejectedSteps + 1;
            continue;
        end

        [Pnew,bcStats] = applyBoundaryConditions(Pnew,cfg,wallType,freestream);
        attemptFallbacks = attemptFallbacks + bcStats.fallbacks;
        Unew = primitiveToConservative(Pnew,gas);
        boundaryFallbacks = boundaryFallbacks + attemptFallbacks;
        accepted = true;
        break;
    end

    if ~accepted
        error(['Time step failed after %d retries at iteration %d. ' ...
            'Minimum rho=%.4e, T=%.4e, p=%.4e.'], ...
            cfg.numerics.maxStepRetries,iteration,lastDiagnostic.minRho, ...
            lastDiagnostic.minT,lastDiagnostic.minP);
    end

    residuals = zeros(1,4);
    for component = 1:4
        change = abs(Unew(ix,jy,component)-U(ix,jy,component));
        residuals(component) = max(change(:))/scales(component);
    end
    maximumResidual = max(residuals);

    residualHistory(iteration,:) = residuals;
    maximumResidualHistory(iteration) = maximumResidual;
    timeStepHistory(iteration) = dt;

    U = Unew;
    P = Pnew;

    if mod(iteration,cfg.numerics.displayEvery) == 0 || iteration == 1
        fprintf(['  %-10s iter %6d | max residual %.3e | ' ...
            'dt %.3e s | retries %d\n'],wallType,iteration, ...
            maximumResidual,dt,retry);
    end

    if iteration >= cfg.numerics.minimumIterations && ...
            maximumResidual < cfg.numerics.tolerance
        converged = true;
        break;
    end
end

residualHistory = residualHistory(1:iteration,:);
maximumResidualHistory = maximumResidualHistory(1:iteration);
timeStepHistory = timeStepHistory(1:iteration);

a = sqrt(gas.gamma.*gas.R.*P.T);
Mach = sqrt(P.u.^2+P.v.^2)./a;
yBar = (y./L).*sqrt(ReL);

mdotIn = trapz(y,P.rho(1,:).*P.u(1,:));
mdotOut = trapz(y,P.rho(end,:).*P.u(end,:));
massErrorPercent = 100.0*abs(mdotOut-mdotIn)/max(abs(mdotIn),eps);

dTdyWall = (-3.0.*P.T(:,1)+4.0.*P.T(:,2)-P.T(:,3))./(2.0*dy);
wallHeatFlux = -P.k(:,1).*dTdyWall;
dudyWall = (-3.0.*P.u(:,1)+4.0.*P.u(:,2)-P.u(:,3))./(2.0*dy);
wallShear = P.mu(:,1).*dudyWall;
skinFrictionCoefficient = 2.0.*wallShear./ ...
    (freestream.rho*freestream.u^2);
% The sharp leading-edge corner is a numerical/physical singularity and is
% excluded from wall-gradient comparisons.
wallHeatFlux(1) = NaN;
wallShear(1) = NaN;
skinFrictionCoefficient(1) = NaN;

solution.wallType = wallType;
solution.config = cfg;
solution.freestream = freestream;
solution.ReL = ReL;
solution.deltaEstimate = deltaEstimate;
solution.x = x;
solution.y = y;
solution.yBar = yBar;
solution.dx = dx;
solution.dy = dy;
solution.state = P;
solution.Mach = Mach;
solution.wallHeatFlux = wallHeatFlux;
solution.wallShear = wallShear;
solution.skinFrictionCoefficient = skinFrictionCoefficient;
solution.residualHistory = residualHistory;
solution.maximumResidualHistory = maximumResidualHistory;
solution.timeStepHistory = timeStepHistory;
solution.iterations = iteration;
solution.finalResidual = maximumResidualHistory(end);
solution.converged = converged;
solution.rejectedSteps = rejectedSteps;
solution.boundaryFallbacks = boundaryFallbacks;
solution.mdotIn = mdotIn;
solution.mdotOut = mdotOut;
solution.massErrorPercent = massErrorPercent;
end

function validateConfiguration(cfg)
if cfg.grid.nx < 5 || cfg.grid.ny < 5
    error('cfg.grid.nx and cfg.grid.ny must both be at least 5.');
end
if cfg.geometry.length <= 0.0
    error('Plate length must be positive.');
end
if cfg.geometry.verticalExtentFactor <= 0.0
    error('The vertical-extent factor must be positive.');
end
if cfg.numerics.cfl <= 0.0 || cfg.numerics.cfl > 1.0
    error('cfg.numerics.cfl must satisfy 0 < CFL <= 1.');
end
if cfg.numerics.maxIterations < 1 || cfg.numerics.minimumIterations < 1 || ...
        cfg.numerics.minimumIterations > cfg.numerics.maxIterations
    error('Iteration limits are inconsistent.');
end
if cfg.numerics.tolerance < 0.0 || cfg.numerics.displayEvery < 1
    error('Tolerance must be nonnegative and displayEvery must be positive.');
end
if cfg.numerics.retryFactor <= 0.0 || cfg.numerics.retryFactor >= 1.0
    error('cfg.numerics.retryFactor must be between 0 and 1.');
end
if cfg.numerics.artificialDissipation < 0.0
    error('Artificial dissipation cannot be negative.');
end
end
