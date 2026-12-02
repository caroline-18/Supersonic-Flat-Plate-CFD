function [P,isValid,diagnostic] = conservativeToPrimitive(U,gas,rhoReference,validation)
%CONSERVATIVETOPRIMITIVE Decode U without clipping nonphysical values.

cv = gas.R/(gas.gamma-1.0);
rho = U(:,:,1);

rhoFloor = validation.minimumDensityRatio*rhoReference;
rhoUsable = rho;
rhoUsable(~isfinite(rhoUsable) | rhoUsable <= rhoFloor) = NaN;

u = U(:,:,2)./rhoUsable;
v = U(:,:,3)./rhoUsable;
e = U(:,:,4)./rhoUsable - 0.5.*(u.^2 + v.^2);
T = e./cv;
p = rho.*gas.R.*T;

isValid = all(isfinite(rho(:))) && all(isfinite(u(:))) && ...
    all(isfinite(v(:))) && all(isfinite(T(:))) && all(isfinite(p(:))) && ...
    all(rho(:) > rhoFloor) && all(T(:) > validation.minimumTemperature) && ...
    all(p(:) > 0.0);

P.rho = rho;
P.u = u;
P.v = v;
P.T = T;
P.p = p;

if isValid
    [P.mu,P.k] = transportProperties(T,gas);
else
    P.mu = NaN(size(T));
    P.k = NaN(size(T));
end

diagnostic.minRho = minFinite(rho);
diagnostic.minT = minFinite(T);
diagnostic.minP = minFinite(p);
end

function [mu,k] = transportProperties(T,gas)
mu = gas.muReference.*(T./gas.temperatureReference).^1.5.* ...
    (gas.temperatureReference+gas.sutherlandConstant)./ ...
    (T+gas.sutherlandConstant);
cv = gas.R/(gas.gamma-1.0);
cp = gas.gamma*cv;
k = mu.*cp./gas.Pr;
end

function value = minFinite(A)
finiteValues = A(isfinite(A));
if isempty(finiteValues)
    value = NaN;
else
    value = min(finiteValues);
end
end

