function [centroid, normal, area] = panelProperties(vertices)
%PANELPROPERTIES Centroid, consistently oriented normal and area of a polygon.
% Vertices are ordered around a triangular or quadrilateral panel.

centroid = mean(vertices, 1);
areaVector = [0, 0, 0];

for k = 2:size(vertices,1)-1
    areaVector = areaVector + 0.5*cross(vertices(k,:)-vertices(1,:), ...
                                      vertices(k+1,:)-vertices(1,:));
end

area = norm(areaVector);
if area <= 100*eps
    error('vlmsd:DegeneratePanel', 'A zero-area panel was generated.');
end
normal = areaVector/area;
end
