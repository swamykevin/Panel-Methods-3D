function mesh = buildSphereMesh(radius,nLatitude,nLongitude)
%BUILDSPHEREMESH Closed outward-oriented polygon mesh for verification.
%
% nLatitude counts pole-to-pole intervals and must be at least 4.

if nLatitude < 4 || nLongitude < 8
    error('vlmsd:SphereResolution','Use at least 4 latitude and 8 longitude divisions.');
end

theta = linspace(0,pi,nLatitude+1);
phi = linspace(0,2*pi,nLongitude+1);
vertices = {};

% North cap.
for k = 1:nLongitude
    vertices{end+1,1} = [spherePoint(radius,theta(1),phi(k)); ...
        spherePoint(radius,theta(2),phi(k)); ...
        spherePoint(radius,theta(2),phi(k+1))]; %#ok<AGROW>
end

% Latitude bands.
for j = 2:nLatitude-1
    for k = 1:nLongitude
        vertices{end+1,1} = [spherePoint(radius,theta(j),phi(k)); ...
            spherePoint(radius,theta(j+1),phi(k)); ...
            spherePoint(radius,theta(j+1),phi(k+1)); ...
            spherePoint(radius,theta(j),phi(k+1))]; %#ok<AGROW>
    end
end

% South cap.
for k = 1:nLongitude
    vertices{end+1,1} = [spherePoint(radius,theta(end-1),phi(k)); ...
        spherePoint(radius,theta(end),phi(k)); ...
        spherePoint(radius,theta(end-1),phi(k+1))]; %#ok<AGROW>
end

np = numel(vertices);
centroids = zeros(np,3); normals = zeros(np,3); areas = zeros(np,1);
for i = 1:np
    [centroids(i,:),normals(i,:),areas(i)] = vlmsd.panelProperties(vertices{i});
    % Guard against an accidental orientation regression.
    if dot(centroids(i,:),normals(i,:)) < 0
        vertices{i} = flipud(vertices{i});
        [centroids(i,:),normals(i,:),areas(i)] = vlmsd.panelProperties(vertices{i});
    end
end

mesh.vertices = vertices;
mesh.centroids = centroids;
mesh.normals = normals;
mesh.areas = areas;
mesh.component = ones(np,1);
mesh.spanIndex = zeros(np,1);
mesh.chordIndex = zeros(np,1);
mesh.wakeVertices = cell(0,1);
mesh.wakeToBody = sparse(0,np);
mesh.referenceArea = pi*radius^2;
mesh.aspectRatio = NaN;
mesh.meanAerodynamicChord = 2*radius;
mesh.momentReference = [0,0,0];
mesh.stripArea = zeros(0,1);
mesh.stripY = zeros(0,1);
end

function p = spherePoint(r,theta,phi)
p = r*[sin(theta)*cos(phi),sin(theta)*sin(phi),cos(theta)];
end
