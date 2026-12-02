function plotComparison(vlm,sd,cfg)
%PLOTCOMPARISON Generate common solver-comparison figures.

outDir = cfg.plot.outputDirectory;
if cfg.plot.saveFigures && ~exist(outDir,'dir')
    mkdir(outDir);
end

% Global coefficients.
f1 = figure('Color','w','Name','Global coefficient comparison');
subplot(1,3,1)
plot(vlm.alphaDeg,vlm.CL,'-o','LineWidth',1.5); hold on
plot(sd.alphaDeg,sd.CL,'-s','LineWidth',1.5)
xlabel('\alpha [deg]'); ylabel('C_L'); grid on; box on
title('Lift curve'); legend('VLM','Source-doublet','Location','northwest')

subplot(1,3,2)
plot(vlm.CL,vlm.CD,'-o','LineWidth',1.5); hold on
plot(sd.CL,sd.CD,'-s','LineWidth',1.5)
xlabel('C_L'); ylabel('Inviscid drag coefficient'); grid on; box on
title('Drag estimates')

subplot(1,3,3)
plot(vlm.alphaDeg,vlm.Cm,'-o','LineWidth',1.5); hold on
plot(sd.alphaDeg,sd.Cm,'-s','LineWidth',1.5)
xlabel('\alpha [deg]'); ylabel('C_m'); grid on; box on
title('Pitching moment')

% Spanwise loading at the requested/nearest angle.
[~,kv] = min(abs(vlm.alphaDeg-cfg.plot.referenceAlphaDeg));
[~,ks] = min(abs(sd.alphaDeg-cfg.plot.referenceAlphaDeg));
f2 = figure('Color','w','Name','Spanwise loading comparison');
plot(vlm.spanY,vlm.ClSpan(:,kv),'-o','LineWidth',1.5); hold on
plot(sd.spanY,sd.ClSpan(:,ks),'-s','LineWidth',1.5)
xlabel('Spanwise coordinate y [m]'); ylabel('Strip c_l'); grid on; box on
title(sprintf('Spanwise loading near \\alpha = %.1f deg',vlm.alphaDeg(kv)))
legend('VLM','Source-doublet','Location','best')

% Source-doublet surface Cp.
f3 = figure('Color','w','Name','Source-doublet pressure coefficient');
hold on
for i = 1:numel(sd.mesh.vertices)
    v = sd.mesh.vertices{i};
    patch('XData',v(:,1),'YData',v(:,2),'ZData',v(:,3), ...
          'FaceColor','flat','CData',sd.Cp(i,ks), ...
          'EdgeColor',[0.35,0.35,0.35],'LineWidth',0.25);
end
axis equal; view(35,25); grid on; box on
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]')
title(sprintf('Source-doublet C_p at \\alpha = %.1f deg',sd.alphaDeg(ks)))
colormap(turbo)
cb3 = colorbar;
cb3.Label.String = 'C_p';

% VLM pressure jump on the zero-thickness mean surface. Unlike the closed
% source-doublet body, VLM resolves Delta Cp = Cp_lower - Cp_upper rather
% than two independent absolute surface-pressure distributions.
[vlmDeltaCp,vlmVertices] = vlmPressureJump(vlm,cfg,kv);
f4 = figure('Color','w','Name','VLM pressure jump');
hold on
for i = 1:numel(vlmVertices)
    v = vlmVertices{i};
    patch('XData',v(:,1),'YData',v(:,2),'ZData',v(:,3), ...
          'FaceColor','flat','CData',vlmDeltaCp(i), ...
          'EdgeColor',[0.35,0.35,0.35],'LineWidth',0.25);
end
axis equal; view(35,25); grid on; box on
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]')
title(sprintf('VLM \\Delta C_p at \\alpha = %.1f deg',vlm.alphaDeg(kv)))
colormap(turbo)
cb4 = colorbar;
cb4.Label.String = '\Delta C_p = C_{p,lower} - C_{p,upper}';

if cfg.plot.saveFigures
    saveFigure(f1,fullfile(outDir,'global_coefficients.png'));
    saveFigure(f2,fullfile(outDir,'spanwise_loading.png'));
    saveFigure(f3,fullfile(outDir,'source_doublet_Cp.png'));
    saveFigure(f4,fullfile(outDir,'vlm_delta_Cp.png'));
end
end

function [deltaCp,vertices] = vlmPressureJump(vlm,cfg,kAlpha)
%VLMPRESSUREJUMP Return panelwise Delta Cp for the plotted VLM solution.

% Keep the plotting routine compatible with either a solver that stores
% Delta Cp directly or one that stores dimensional panel circulation.
vertices = vlmPanelVertices(vlm);
nPanels = numel(vertices);

cpNames = {'deltaCp','DeltaCp','dCp','CpJump','cpJump','pressureJump','Cp'};
for i = 1:numel(cpNames)
    if isfield(vlm,cpNames{i})
        deltaCp = panelColumn(vlm.(cpNames{i}),nPanels,kAlpha,cpNames{i});
        return
    end
end

gammaNames = {'Gamma','gamma','circulation','panelGamma', ...
              'GammaHistory','gammaHistory','circulationHistory'};
gamma = [];
for i = 1:numel(gammaNames)
    if isfield(vlm,gammaNames{i})
        gamma = panelColumn(vlm.(gammaNames{i}),nPanels,kAlpha,gammaNames{i});
        break
    end
end
if isempty(gamma)
    error('vlmsd:plotComparison:MissingVLMLoading', ...
        ['The VLM result must contain panelwise deltaCp or dimensional ', ...
         'circulation (Gamma/gamma/circulation/panelGamma).']);
end

Uinf = freestreamSpeed(vlm,cfg);
panelChord = zeros(nPanels,1);
for i = 1:nPanels
    panelChord(i) = chordwisePanelWidth(vertices{i});
end

% q_inf*DeltaCp*dx*dy = rho*Uinf*Gamma*dy, hence
% DeltaCp = 2*Gamma/(Uinf*dx). The integrated pressure-jump loading is
% therefore consistent with the Kutta-Joukowski force used by the solver.
deltaCp = 2*gamma./(Uinf*panelChord);
end

function vertices = vlmPanelVertices(vlm)
if isfield(vlm,'mesh') && isfield(vlm.mesh,'vertices')
    vertices = vlm.mesh.vertices;
elseif isfield(vlm,'mesh') && isfield(vlm.mesh,'panelVertices')
    vertices = vlm.mesh.panelVertices;
elseif isfield(vlm,'vertices')
    vertices = vlm.vertices;
else
    error('vlmsd:plotComparison:MissingVLMMesh', ...
        'The VLM result must contain mesh.vertices or panel vertices.');
end
if ~iscell(vertices) || isempty(vertices)
    error('vlmsd:plotComparison:InvalidVLMMesh', ...
        'VLM panel vertices must be a nonempty cell array.');
end
end

function values = panelColumn(data,nPanels,kAlpha,fieldName)
if iscell(data)
    k = min(kAlpha,numel(data));
    values = data{k}(:);
elseif isvector(data) && numel(data)==nPanels
    values = data(:);
elseif size(data,1)==nPanels
    k = min(kAlpha,size(data,2));
    values = data(:,k);
elseif size(data,2)==nPanels
    k = min(kAlpha,size(data,1));
    values = data(k,:).';
else
    error('vlmsd:plotComparison:InvalidPanelData', ...
        '%s must contain one value per VLM panel and angle.',fieldName);
end
if numel(values)~=nPanels || any(~isfinite(values))
    error('vlmsd:plotComparison:InvalidPanelData', ...
        '%s contains invalid or non-finite panel data.',fieldName);
end
end

function Uinf = freestreamSpeed(vlm,cfg)
names = {'Uinf','Vinf','freestreamSpeed','speed','velocity','U','V'};
containers = {vlm};
if isfield(cfg,'flow'), containers{end+1} = cfg.flow; end
for j = 1:numel(containers)
    s = containers{j};
    for i = 1:numel(names)
        if isfield(s,names{i})
            value = s.(names{i});
            if isnumeric(value) && isscalar(value) && isfinite(value) && value>0
                Uinf = value;
                return
            end
        end
    end
end
error('vlmsd:plotComparison:MissingFreestreamSpeed', ...
    ['The VLM result or cfg.flow must provide a positive scalar ', ...
     'Uinf, Vinf, freestreamSpeed, speed, velocity, U or V.']);
end

function dx = chordwisePanelWidth(v)
if ~isnumeric(v) || size(v,1)~=4 || size(v,2)<3 || any(~isfinite(v(:)))
    error('vlmsd:plotComparison:InvalidPanelGeometry', ...
        'Each VLM panel must have four finite three-dimensional vertices.');
end

% The two vertices at each spanwise station define a chordwise edge. This
% is independent of clockwise/counter-clockwise vertex ordering.
[~,order] = sort(v(:,2));
dx1 = norm(v(order(1),1:3)-v(order(2),1:3));
dx2 = norm(v(order(3),1:3)-v(order(4),1:3));
dx = 0.5*(dx1+dx2);
if ~(isfinite(dx) && dx>0)
    error('vlmsd:plotComparison:InvalidPanelGeometry', ...
        'A VLM panel has zero or invalid chordwise width.');
end
end

function saveFigure(fig,fileName)
if exist('exportgraphics','file')==2
    exportgraphics(fig,fileName,'Resolution',180);
else
    print(fig,fileName,'-dpng','-r180');
end
end
