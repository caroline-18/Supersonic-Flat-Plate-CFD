function [E,F] = computeFluxes(P,gas,dx,dy,outerDirection)
%COMPUTEFLUXES Construct complete Navier-Stokes E and F flux vectors.
% For a forward outer flux divergence (predictor), the derivatives inside
% the viscous flux in that coordinate direction are backward. For the
% backward outer divergence (corrector), the internal derivatives are
% forward. Cross-direction derivatives are central.

if strcmpi(outerDirection,'forward')
    internalDirection = 'backward';
elseif strcmpi(outerDirection,'backward')
    internalDirection = 'forward';
else
    error('outerDirection must be forward or backward.');
end

lambda = -(2.0/3.0).*P.mu;
Et = P.rho.*(gas.R/(gas.gamma-1.0).*P.T + ...
    0.5.*(P.u.^2+P.v.^2));

% E flux: x derivatives opposite to dE/dx; y derivatives central.
dudxE = fdDerivative(P.u,dx,1,internalDirection);
dvdxE = fdDerivative(P.v,dx,1,internalDirection);
dTdxE = fdDerivative(P.T,dx,1,internalDirection);
dudyE = fdDerivative(P.u,dy,2,'central');
dvdyE = fdDerivative(P.v,dy,2,'central');

tauxxE = lambda.*(dudxE+dvdyE) + 2.0.*P.mu.*dudxE;
tauxyE = P.mu.*(dudyE+dvdxE);
qxE = -P.k.*dTdxE;

E = zeros(size(P.rho,1),size(P.rho,2),4);
E(:,:,1) = P.rho.*P.u;
E(:,:,2) = P.rho.*P.u.^2 + P.p - tauxxE;
E(:,:,3) = P.rho.*P.u.*P.v - tauxyE;
E(:,:,4) = (Et+P.p).*P.u - P.u.*tauxxE - P.v.*tauxyE + qxE;

% F flux: y derivatives opposite to dF/dy; x derivatives central.
dudyF = fdDerivative(P.u,dy,2,internalDirection);
dvdyF = fdDerivative(P.v,dy,2,internalDirection);
dTdyF = fdDerivative(P.T,dy,2,internalDirection);
dudxF = fdDerivative(P.u,dx,1,'central');
dvdxF = fdDerivative(P.v,dx,1,'central');

tauyyF = lambda.*(dudxF+dvdyF) + 2.0.*P.mu.*dvdyF;
tauxyF = P.mu.*(dudyF+dvdxF);
qyF = -P.k.*dTdyF;

F = zeros(size(P.rho,1),size(P.rho,2),4);
F(:,:,1) = P.rho.*P.v;
F(:,:,2) = P.rho.*P.u.*P.v - tauxyF;
F(:,:,3) = P.rho.*P.v.^2 + P.p - tauyyF;
F(:,:,4) = (Et+P.p).*P.v - P.u.*tauxyF - P.v.*tauyyF + qyF;
end

