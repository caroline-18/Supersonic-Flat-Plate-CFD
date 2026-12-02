function U = primitiveToConservative(P,gas)
%PRIMITIVETOCONSERVATIVE Encode primitive variables as [rho,rho*u,rho*v,Et].

cv = gas.R/(gas.gamma-1.0);
e = cv.*P.T;
Et = P.rho.*(e + 0.5.*(P.u.^2 + P.v.^2));

U = zeros(size(P.rho,1),size(P.rho,2),4);
U(:,:,1) = P.rho;
U(:,:,2) = P.rho.*P.u;
U(:,:,3) = P.rho.*P.v;
U(:,:,4) = Et;
end

