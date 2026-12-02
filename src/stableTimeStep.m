function dt = stableTimeStep(P,gas,dx,dy,cfl)
%STABLETIMESTEP Global explicit convective/acoustic/diffusive stability step.

a = sqrt(gas.gamma.*gas.R.*P.T);
nuEffective = max((4.0/3.0).*P.mu, ...
    gas.gamma.*P.mu./gas.Pr)./P.rho;

denominator = abs(P.u)./dx + abs(P.v)./dy + ...
    a.*sqrt(1.0/dx^2+1.0/dy^2) + ...
    2.0.*nuEffective.*(1.0/dx^2+1.0/dy^2);

interior = denominator(2:end-1,2:end-1);
dt = cfl*min(1.0./interior(:));

if ~isfinite(dt) || dt <= 0.0
    error('The stability calculation produced an invalid time step.');
end
end

