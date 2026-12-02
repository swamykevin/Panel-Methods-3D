%% VLM versus constant source-doublet panel-method comparison
% Run this script from the repository root.

clear; close all; clc
repoRoot = fileparts(mfilename('fullpath'));
if isempty(repoRoot), repoRoot = pwd; end
addpath(repoRoot);
cd(repoRoot);

cfg = vlmsd.defaultCase();

fprintf('============================================================\n');
fprintf(' VLM versus 3-D constant source-doublet panel method\n');
fprintf('============================================================\n');
fprintf('Wing: AR %.3f, taper %.3f, LE sweep %.1f deg, NACA 00%02.0f\n', ...
    cfg.wing.span^2/(0.5*cfg.wing.rootChord*(1+cfg.wing.taperRatio)*cfg.wing.span), ...
    cfg.wing.taperRatio,cfg.wing.sweepLEDeg,100*cfg.wing.thicknessRatio);
fprintf('Mesh: %d chordwise x %d full-span panels\n\n', ...
    cfg.mesh.nChord,cfg.mesh.nSpan);

[vlmMesh,sdMesh,geom] = vlmsd.buildWingMeshes(cfg);
vlmResult = vlmsd.solveVLM(vlmMesh,cfg.flow,cfg.vlm);
sdResult  = vlmsd.solveSourceDoublet(sdMesh,cfg.flow,cfg.sourceDoublet);

vlmsd.plotComparison(vlmResult,sdResult,cfg);

% A machine-readable table for plotting or regression comparisons.
comparison = table(cfg.flow.alphaDeg(:),vlmResult.CL(:),sdResult.CL(:), ...
    vlmResult.CD(:),sdResult.CD(:),vlmResult.Cm(:),sdResult.Cm(:), ...
    'VariableNames',{'alpha_deg','CL_VLM','CL_SourceDoublet', ...
    'CDi_VLM','CDpressure_SourceDoublet','Cm_VLM','Cm_SourceDoublet'});

if ~exist(cfg.plot.outputDirectory,'dir'), mkdir(cfg.plot.outputDirectory); end
writetable(comparison,fullfile(cfg.plot.outputDirectory,'comparison_summary.csv'));
save(fullfile(cfg.plot.outputDirectory,'comparison_workspace.mat'), ...
     'cfg','geom','vlmResult','sdResult');

pVLM = polyfit(vlmResult.alphaDeg,vlmResult.CL,1);
pSD  = polyfit(sdResult.alphaDeg,sdResult.CL,1);
fprintf('\n=== COMPARISON SUMMARY ===\n');
fprintf('VLM matrix rcond             : %.3e\n',vlmResult.matrixRcond);
fprintf('Source-doublet matrix rcond  : %.3e\n',sdResult.matrixRcond);
fprintf('VLM dCL/dalpha               : %.5f per deg\n',pVLM(1));
fprintf('Source-doublet dCL/dalpha    : %.5f per deg\n',pSD(1));
fprintf('Maximum source-flux residual : %.3e\n',max(sdResult.sourceFluxResidual));
fprintf('Results written to: %s\n',fullfile(repoRoot,cfg.plot.outputDirectory));

disp(comparison)
