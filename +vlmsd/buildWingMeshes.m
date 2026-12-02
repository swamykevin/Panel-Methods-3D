function [vlmMesh, sdMesh, geom] = buildWingMeshes(cfg)
%BUILDWINGMESHES Create matched VLM mean-surface and closed-body meshes.

nx = cfg.mesh.nChord;
ny = cfg.mesh.nSpan;
if mod(ny,2) ~= 0
    error('vlmsd:EvenSpanMesh', 'cfg.mesh.nSpan must be even.');
end

b  = cfg.wing.span;
cr = cfg.wing.rootChord;
ct = cr*cfg.wing.taperRatio;

% Cosine spacing at the leading/trailing edges and both wing tips.
xi = 0.5*(1-cos(pi*(0:nx)/nx));
yNodes = -(b/2)*cos(pi*(0:ny)/ny);

upper = zeros(nx+1,ny+1,3);
lower = zeros(nx+1,ny+1,3);
meanSurface = zeros(nx+1,ny+1,3);

for j = 1:ny+1
    y = yNodes(j);
    eta = abs(y)/(b/2);
    chord = cr + (ct-cr)*eta;
    xLE = abs(y)*tand(cfg.wing.sweepLEDeg);
    zBase = abs(y)*tand(cfg.wing.dihedralDeg);
    twist = deg2rad(cfg.wing.tipTwistDeg*eta);

    for i = 1:nx+1
        xbar = xi(i);
        yt = nacaThickness(xbar, cfg.wing.thicknessRatio)*chord;
        xRel = (xbar-0.25)*chord;
        xQC = xLE + 0.25*chord;

        [xu,zu] = rotateSection(xRel, yt,  twist, xQC, zBase);
        [xl,zl] = rotateSection(xRel,-yt,  twist, xQC, zBase);
        [xm,zm] = rotateSection(xRel, 0.0, twist, xQC, zBase);

        upper(i,j,:)       = [xu,y,zu];
        lower(i,j,:)       = [xl,y,zl];
        meanSurface(i,j,:) = [xm,y,zm];
    end
end

% Reference geometry uses projected planform quantities.
Sref = 0.5*(cr+ct)*b;
AR = b^2/Sref;
MAC = (2/3)*cr*(1+cfg.wing.taperRatio+cfg.wing.taperRatio^2) ...
                    /(1+cfg.wing.taperRatio);
yMAC = (b/6)*(1+2*cfg.wing.taperRatio)/(1+cfg.wing.taperRatio);
xLEMAC = yMAC*tand(cfg.wing.sweepLEDeg);
momentRef = [xLEMAC+0.25*MAC, 0, yMAC*tand(cfg.wing.dihedralDeg)];

geom.xi = xi;
geom.yNodes = yNodes;
geom.upperNodes = upper;
geom.lowerNodes = lower;
geom.meanNodes = meanSurface;
geom.referenceArea = Sref;
geom.aspectRatio = AR;
geom.meanAerodynamicChord = MAC;
geom.momentReference = momentRef;
geom.stripArea = zeros(ny,1);
geom.stripY = zeros(ny,1);
for j = 1:ny
    y1 = yNodes(j); y2 = yNodes(j+1);
    c1 = cr + (ct-cr)*abs(y1)/(b/2);
    c2 = cr + (ct-cr)*abs(y2)/(b/2);
    geom.stripArea(j) = 0.5*(c1+c2)*(y2-y1);
    geom.stripY(j) = 0.5*(y1+y2);
end

vlmMesh = makeVLMMesh(meanSurface, geom, cfg);
sdMesh  = makeSourceDoubletMesh(upper, lower, geom, cfg);
end

function mesh = makeVLMMesh(nodes, geom, cfg)
nx = cfg.mesh.nChord;
ny = cfg.mesh.nSpan;
np = nx*ny;

mesh.boundA = zeros(np,3);
mesh.boundB = zeros(np,3);
mesh.control = zeros(np,3);
mesh.normal = zeros(np,3);
mesh.area = zeros(np,1);
mesh.spanIndex = zeros(np,1);
mesh.chordIndex = zeros(np,1);
mesh.vertices = cell(np,1);

p = 0;
for j = 1:ny
    for i = 1:nx
        p = p+1;
        p11 = squeeze(nodes(i,  j,  :))';
        p21 = squeeze(nodes(i+1,j,  :))';
        p22 = squeeze(nodes(i+1,j+1,:))';
        p12 = squeeze(nodes(i,  j+1,:))';
        verts = [p11;p21;p22;p12];
        [~,n,a] = vlmsd.panelProperties(verts);

        mesh.boundA(p,:) = p11 + 0.25*(p21-p11);
        mesh.boundB(p,:) = p12 + 0.25*(p22-p12);
        cLeft  = p11 + 0.75*(p21-p11);
        cRight = p12 + 0.75*(p22-p12);
        mesh.control(p,:) = 0.5*(cLeft+cRight);
        mesh.normal(p,:) = n;
        mesh.area(p) = a;
        mesh.spanIndex(p) = j;
        mesh.chordIndex(p) = i;
        mesh.vertices{p} = verts;
    end
end

mesh.referenceArea = geom.referenceArea;
mesh.aspectRatio = geom.aspectRatio;
mesh.meanAerodynamicChord = geom.meanAerodynamicChord;
mesh.momentReference = geom.momentReference;
mesh.stripArea = geom.stripArea;
mesh.stripY = geom.stripY;
end

function mesh = makeSourceDoubletMesh(upper, lower, geom, cfg)
nx = cfg.mesh.nChord;
ny = cfg.mesh.nSpan;

vertices = {};
component = [];
spanIndex = [];
chordIndex = [];
upperIndex = zeros(nx,ny);
lowerIndex = zeros(nx,ny);

% Upper surface: outward normal points away from the wing (+z locally).
for j = 1:ny
    for i = 1:nx
        v = [squeeze(upper(i,j,:))'; squeeze(upper(i+1,j,:))'; ...
             squeeze(upper(i+1,j+1,:))'; squeeze(upper(i,j+1,:))'];
        [vertices,component,spanIndex,chordIndex,idx] = ...
            appendPanel(vertices,component,spanIndex,chordIndex,v,1,j,i);
        upperIndex(i,j) = idx;
    end
end

% Lower surface: reverse ordering for an outward (-z locally) normal.
for j = 1:ny
    for i = 1:nx
        v = [squeeze(lower(i,j,:))'; squeeze(lower(i,j+1,:))'; ...
             squeeze(lower(i+1,j+1,:))'; squeeze(lower(i+1,j,:))'];
        [vertices,component,spanIndex,chordIndex,idx] = ...
            appendPanel(vertices,component,spanIndex,chordIndex,v,2,j,i);
        lowerIndex(i,j) = idx;
    end
end

% Close both tips. Degenerate zero-thickness LE/TE caps are skipped.
for i = 1:nx
    vLeft = [squeeze(upper(i,1,:))'; squeeze(lower(i,1,:))'; ...
             squeeze(lower(i+1,1,:))'; squeeze(upper(i+1,1,:))'];
    [vertices,component,spanIndex,chordIndex] = ...
        appendPanelIfFinite(vertices,component,spanIndex,chordIndex,vLeft,3,0,i);

    vRight = [squeeze(upper(i,end,:))'; squeeze(upper(i+1,end,:))'; ...
              squeeze(lower(i+1,end,:))'; squeeze(lower(i,end,:))'];
    [vertices,component,spanIndex,chordIndex] = ...
        appendPanelIfFinite(vertices,component,spanIndex,chordIndex,vRight,4,0,i);
end

nb = numel(vertices);
centroids = zeros(nb,3); normals = zeros(nb,3); areas = zeros(nb,1);
for p = 1:nb
    [centroids(p,:),normals(p,:),areas(p)] = vlmsd.panelProperties(vertices{p});
end

% Flat, force-free doublet wake. Its strength is the upper/lower TE jump.
wakeVertices = cell(ny,1);
wakeLength = cfg.sourceDoublet.wakeLengthSpan*cfg.wing.span;
for j = 1:ny
    te1 = 0.5*(squeeze(upper(end,j,:))'+squeeze(lower(end,j,:))');
    te2 = 0.5*(squeeze(upper(end,j+1,:))'+squeeze(lower(end,j+1,:))');
    far1 = te1 + [wakeLength,0,0];
    far2 = te2 + [wakeLength,0,0];
    wakeVertices{j} = [te1;far1;far2;te2]; % +z-oriented wake sheet
end

wakeToBody = sparse(ny,nb);
for j = 1:ny
    wakeToBody(j,upperIndex(nx,j)) =  1;
    wakeToBody(j,lowerIndex(nx,j)) = -1;
end

mesh.vertices = vertices;
mesh.centroids = centroids;
mesh.normals = normals;
mesh.areas = areas;
mesh.component = component(:);
mesh.spanIndex = spanIndex(:);
mesh.chordIndex = chordIndex(:);
mesh.upperIndex = upperIndex;
mesh.lowerIndex = lowerIndex;
mesh.wakeVertices = wakeVertices;
mesh.wakeToBody = wakeToBody;
mesh.referenceArea = geom.referenceArea;
mesh.aspectRatio = geom.aspectRatio;
mesh.meanAerodynamicChord = geom.meanAerodynamicChord;
mesh.momentReference = geom.momentReference;
mesh.stripArea = geom.stripArea;
mesh.stripY = geom.stripY;
end

function [x,z] = rotateSection(xRel,zRel,theta,xQC,zBase)
x = xQC + xRel*cos(theta) + zRel*sin(theta);
z = zBase - xRel*sin(theta) + zRel*cos(theta);
end

function yt = nacaThickness(x,t)
% Closed trailing-edge NACA 00xx thickness polynomial.
yt = 5*t*(0.2969*sqrt(max(x,0))-0.1260*x-0.3516*x.^2 ...
          +0.2843*x.^3-0.1036*x.^4);
end

function [vertices,component,spanIndex,chordIndex,idx] = ...
    appendPanel(vertices,component,spanIndex,chordIndex,v,tag,j,i)
idx = numel(vertices)+1;
vertices{idx,1} = v;
component(idx,1) = tag;
spanIndex(idx,1) = j;
chordIndex(idx,1) = i;
end

function [vertices,component,spanIndex,chordIndex] = ...
    appendPanelIfFinite(vertices,component,spanIndex,chordIndex,v,tag,j,i)
areaVector = [0,0,0];
for k = 2:size(v,1)-1
    areaVector = areaVector + 0.5*cross(v(k,:)-v(1,:),v(k+1,:)-v(1,:));
end
if norm(areaVector) > 1.0e-12
    [vertices,component,spanIndex,chordIndex] = ...
        appendPanel(vertices,component,spanIndex,chordIndex,v,tag,j,i);
end
end
