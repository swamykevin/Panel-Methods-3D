% VLM vs. source-doublet panel-method comparison.
%
% Entry point
%   run_comparison                  - Run the documented baseline case.
%
% Solvers
%   vlmsd.solveVLM                  - Horseshoe vortex-lattice solver.
%   vlmsd.solveSourceDoublet        - Constant source-doublet panel solver.
%
% Geometry and configuration
%   vlmsd.defaultCase               - Baseline configuration structure.
%   vlmsd.buildWingMeshes           - Matched mean-surface/closed-body meshes.
%   vlmsd.buildSphereMesh           - Analytic verification geometry.
%
% Tests
%   tests/run_tests                 - Physics and regression checks.
