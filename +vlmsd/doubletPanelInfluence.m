function C = doubletPanelInfluence(fieldPoint,vertices,isSelf)
%DOUBLETPANELINFLUENCE Constant-doublet potential influence coefficient.
% The coefficient is the physical oriented solid angle divided by 4*pi.
% The -1/2 diagonal is the interior-side limiting value used by the direct
% Dirichlet (Morino) formulation implemented in solveSourceDoublet.

if isSelf
    C = -0.5;
    return
end

omega = 0;
v1 = vertices(1,:)-fieldPoint;
for k = 2:size(vertices,1)-1
    v2 = vertices(k,:)-fieldPoint;
    v3 = vertices(k+1,:)-fieldPoint;
    numerator = dot(v1,cross(v2,v3));
    denominator = norm(v1)*norm(v2)*norm(v3) ...
        +dot(v1,v2)*norm(v3)+dot(v2,v3)*norm(v1)+dot(v3,v1)*norm(v2);
    omega = omega+2*atan2(numerator,denominator);
end

% The triangle formula uses observer-to-vertex vectors and therefore has
% the opposite sign to integral(n dot (P-Q)/r^3 dS).
C = -omega/(4*pi);
end
