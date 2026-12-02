function run_tests()
%RUN_TESTS Lightweight physics and regression checks.

repoRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(repoRoot);

fprintf('\n1/2  Source-doublet sphere verification\n');
mesh = vlmsd.buildSphereMesh(1.0,8,16);
flow.rho = 1.225;
flow.speed = 20;
flow.alphaDeg = 0;
options.sourceQuadratureOrder = 4;
options.gradientNeighbours = 10;
options.matrixRcondWarning = 1e-12;
result = vlmsd.solveSourceDoublet(mesh,flow,options);

x = mesh.centroids(:,1)./sqrt(sum(mesh.centroids.^2,2));
CpExact = 1-2.25*(1-x.^2);
cpRms = sqrt(mean((result.Cp(:,1)-CpExact).^2));
assert(cpRms < 0.45,'Sphere Cp RMS error is too large: %.4f',cpRms);
assert(abs(result.CL(1)) < 0.08,'Sphere produced non-zero lift: %.4f',result.CL(1));
assert(result.sourceFluxResidual(1) < 1e-10,'Closed-mesh source flux check failed.');
fprintf('     Cp RMS error = %.4f\n',cpRms);

fprintf('2/2  Matched-wing sign and consistency checks\n');
cfg = vlmsd.defaultCase();
cfg.flow.alphaDeg = [-3,3];
cfg.mesh.nChord = 4;
cfg.mesh.nSpan = 8;
cfg.wing.taperRatio = 1.0;
cfg.wing.sweepLEDeg = 0.0;
cfg.wing.dihedralDeg = 0.0;
cfg.wing.tipTwistDeg = 0.0;
cfg.sourceDoublet.sourceQuadratureOrder = 3;
[vlmMesh,sdMesh] = vlmsd.buildWingMeshes(cfg);
vlm = vlmsd.solveVLM(vlmMesh,cfg.flow,cfg.vlm);
sd = vlmsd.solveSourceDoublet(sdMesh,cfg.flow,cfg.sourceDoublet);

assert(diff(vlm.CL)>0,'VLM lift slope must be positive.');
assert(diff(sd.CL)>0,'Source-doublet lift slope must be positive.');
assert(diff(sd.CL)/6>0.003,'Source-doublet lift response is unexpectedly weak.');
assert(abs(sum(sd.CL))<0.04,'Symmetric wing should have nearly antisymmetric lift.');
assert(vlm.matrixRcond>1e-12,'VLM matrix is effectively singular.');
assert(sd.matrixRcond>1e-12,'Source-doublet matrix is effectively singular.');
assert(max(sd.sourceFluxResidual)<1e-8,'Wing mesh is not sufficiently closed.');
fprintf('     VLM dCL/dalpha = %.4f per deg\n',diff(vlm.CL)/6);
fprintf('     S-D dCL/dalpha = %.4f per deg\n',diff(sd.CL)/6);
fprintf('\nAll tests passed.\n');
end
