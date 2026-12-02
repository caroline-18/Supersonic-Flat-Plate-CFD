% ANDERSON CHAPTER 10 SUPERSONIC FLAT-PLATE SOLVER
%
% Scripts
%   run_comparison              - Run and compare isothermal/adiabatic walls.
%   tests/run_smoke_test        - Short finite-field and BC regression test.
%
% Solver functions
%   defaultFlatPlateConfig      - Return the reference configuration.
%   solveFlatPlateMacCormack    - Solve one wall-temperature case.
%   applyBoundaryConditions     - Apply inlet, top, outlet, wall and corner BCs.
%   computeFluxes               - Build E and F fluxes with Anderson stencils.
%   conservativeToPrimitive     - Decode the conservative state.
%   primitiveToConservative     - Encode the conservative state.
%   stableTimeStep              - Calculate the global explicit time step.
%   plotComparisonResults       - Create BC comparison plots.

