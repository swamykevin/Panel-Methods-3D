function cfg = defaultCase()
%DEFAULTCASE Return the documented baseline comparison case.
%
% The same planform, angle-of-attack sweep, freestream, reference area and
% discretisation are supplied to both solvers.  VLM uses the mean surface;
% the source-doublet method uses a closed NACA 00xx surface and a wake.

cfg.flow.rho       = 1.225;          % kg/m^3
cfg.flow.speed     = 30.0;           % m/s
cfg.flow.alphaDeg  = -4:2:10;        % deg

cfg.wing.span             = 6.0;     % projected span, m
cfg.wing.rootChord        = 1.20;    % m
cfg.wing.taperRatio       = 0.60;    % c_tip/c_root
cfg.wing.sweepLEDeg       = -10.0;    % leading-edge sweep, deg
cfg.wing.dihedralDeg      = 0.0;     % deg
cfg.wing.tipTwistDeg      = -2.0;    % linear washout, deg
cfg.wing.thicknessRatio   = 0.12;    % NACA 0012 when set to 0.12

cfg.mesh.nChord = 8;
cfg.mesh.nSpan  = 16;                % full-span panels; use an even number

cfg.vlm.coreRadius      = 1.0e-10;

cfg.sourceDoublet.sourceQuadratureOrder = 4;
cfg.sourceDoublet.gradientNeighbours    = 10;
cfg.sourceDoublet.wakeLengthSpan        = 25;
cfg.sourceDoublet.matrixRcondWarning     = 1.0e-11;

cfg.plot.referenceAlphaDeg = 6;
cfg.plot.saveFigures       = true;
cfg.plot.outputDirectory   = 'results';
end
