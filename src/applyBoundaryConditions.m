function [P,stats] = applyBoundaryConditions(P,cfg,wallType,freestream)
%APPLYBOUNDARYCONDITIONS Apply Chapter 10 primitive-variable boundary data.

nx = size(P.rho,1);
ny = size(P.rho,2);
if nx < 3 || ny < 3
    error('At least a 3 x 3 grid is required.');
end

stats.fallbacks = 0;

% Inlet, excluding the leading-edge corner which is set last.
P.u(1,2:ny) = freestream.u;
P.v(1,2:ny) = 0.0;
P.p(1,2:ny) = freestream.p;
P.T(1,2:ny) = freestream.T;

% Upper freestream boundary.
P.u(:,ny) = freestream.u;
P.v(:,ny) = 0.0;
P.p(:,ny) = freestream.p;
P.T(:,ny) = freestream.T;

% Supersonic outflow: second-order linear extrapolation. If pressure or
% temperature extrapolation is nonphysical, use local first-order data.
j = 2:ny-1;
P.u(nx,j) = 2.0.*P.u(nx-1,j)-P.u(nx-2,j);
P.v(nx,j) = 2.0.*P.v(nx-1,j)-P.v(nx-2,j);

pOut = 2.0.*P.p(nx-1,j)-P.p(nx-2,j);
TOut = 2.0.*P.T(nx-1,j)-P.T(nx-2,j);
badP = ~isfinite(pOut) | pOut <= 0.0;
badT = ~isfinite(TOut) | TOut <= cfg.validation.minimumTemperature;
pOut(badP) = P.p(nx-1,j(badP));
TOut(badT) = P.T(nx-1,j(badT));
stats.fallbacks = stats.fallbacks + sum(badP) + sum(badT);
P.p(nx,j) = pOut;
P.T(nx,j) = TOut;

% Plate: no slip/no penetration and linearly extrapolated pressure.
i = 2:nx;
P.u(i,1) = 0.0;
P.v(i,1) = 0.0;
pWall = 2.0.*P.p(i,2)-P.p(i,3);
badP = ~isfinite(pWall) | pWall <= 0.0;
pWall(badP) = P.p(i(badP),2);
stats.fallbacks = stats.fallbacks + sum(badP);
P.p(i,1) = pWall;

switch lower(wallType)
    case 'isothermal'
        P.T(i,1) = cfg.wall.isothermalTemperatureRatio*freestream.T;

    case 'adiabatic'
        if cfg.wall.adiabaticOrder == 1
            P.T(i,1) = P.T(i,2);
        elseif cfg.wall.adiabaticOrder == 2
            P.T(i,1) = (4.0.*P.T(i,2)-P.T(i,3))./3.0;
        else
            error('cfg.wall.adiabaticOrder must be 1 or 2.');
        end
        badT = ~isfinite(P.T(i,1)) | ...
            P.T(i,1) <= cfg.validation.minimumTemperature;
        wallTemperature = P.T(i,1);
        adjacentTemperature = P.T(i,2);
        wallTemperature(badT) = adjacentTemperature(badT);
        P.T(i,1) = wallTemperature;
        stats.fallbacks = stats.fallbacks + sum(badT);

    otherwise
        error('wallType must be isothermal or adiabatic.');
end

% Leading-edge corner convention supersedes the inlet and plate values.
P.u(1,1) = 0.0;
P.v(1,1) = 0.0;
P.p(1,1) = freestream.p;
P.T(1,1) = freestream.T;

% Recompute all dependent primitive properties consistently.
P.rho = P.p./(cfg.gas.R.*P.T);
[P.mu,P.k] = transportProperties(P.T,cfg.gas);
end

function [mu,k] = transportProperties(T,gas)
mu = gas.muReference.*(T./gas.temperatureReference).^1.5.* ...
    (gas.temperatureReference+gas.sutherlandConstant)./ ...
    (T+gas.sutherlandConstant);
cv = gas.R/(gas.gamma-1.0);
cp = gas.gamma*cv;
k = mu.*cp./gas.Pr;
end

