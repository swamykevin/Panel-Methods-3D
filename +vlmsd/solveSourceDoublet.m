function result = solveSourceDoublet(mesh,flow,options)
%SOLVESOURCEDOUBLET Low-order source-doublet Dirichlet panel method.
%
% Source strengths are fixed by the Neumann boundary condition,
%   sigma = V_inf dot n.
% Constant body-doublet strengths are found by setting the internal
% perturbation potential to zero.  A force-free doublet wake imposes the
% trailing-edge potential jump (Morino Kutta condition).

nb = numel(mesh.vertices);
nw = numel(mesh.wakeVertices);
B = zeros(nb,nb);
Cbody = zeros(nb,nb);

fprintf('Building source-doublet matrices (%d body, %d wake panels)...\n',nb,nw);
for i = 1:nb
    for j = 1:nb
        B(i,j) = vlmsd.sourcePanelInfluence(mesh.centroids(i,:), ...
            mesh.vertices{j},options.sourceQuadratureOrder,i==j);
        Cbody(i,j) = vlmsd.doubletPanelInfluence(mesh.centroids(i,:), ...
            mesh.vertices{j},i==j);
    end
end

Cwake = zeros(nb,nw);
for i = 1:nb
    for j = 1:nw
        Cwake(i,j) = vlmsd.doubletPanelInfluence(mesh.centroids(i,:), ...
                                                 mesh.wakeVertices{j},false);
    end
end

A = Cbody+Cwake*mesh.wakeToBody;
matrixRcond = rcond(A);
if matrixRcond < options.matrixRcondWarning
    warning('vlmsd:IllConditionedSourceDoublet', ...
        'Source-doublet matrix rcond is %.3e. Refine/check the mesh.',matrixRcond);
end

alpha = flow.alphaDeg(:)';
na = numel(alpha);
Vinf = zeros(na,3);
sigma = zeros(nb,na);
for k = 1:na
    Vinf(k,:) = flow.speed*[cosd(alpha(k)),0,sind(alpha(k))];
    sigma(:,k) = mesh.normals*Vinf(k,:)';
end

% Direct Dirichlet equation: C*mu = -B*sigma.
mu = A\(-B*sigma);

CL = zeros(1,na); CDp = zeros(1,na); Cm = zeros(1,na);
Cp = zeros(nb,na); surfaceVelocity = cell(na,1); forces = cell(na,1);
ClSpan = zeros(numel(mesh.stripY),na);
sourceFluxResidual = zeros(1,na);

for k = 1:na
    [surfaceVelocity{k},Cp(:,k)] = vlmsd.surfacePotentialGradient( ...
        mesh,mu(:,k),Vinf(k,:),options.gradientNeighbours);

    q = 0.5*flow.rho*flow.speed^2;
    dF = -q*(Cp(:,k).*mesh.areas).*mesh.normals;
    dragDirection = Vinf(k,:)/flow.speed;
    liftDirection = [-sind(alpha(k)),0,cosd(alpha(k))];
    F = sum(dF,1);
    CL(k) = dot(F,liftDirection)/(q*mesh.referenceArea);
    CDp(k) = dot(F,dragDirection)/(q*mesh.referenceArea);

    moment = [0,0,0];
    for i = 1:nb
        moment = moment+cross(mesh.centroids(i,:)-mesh.momentReference,dF(i,:));
    end
    Cm(k) = moment(2)/(q*mesh.referenceArea*mesh.meanAerodynamicChord);

    for j = 1:numel(mesh.stripY)
        ids = mesh.spanIndex==j & (mesh.component==1 | mesh.component==2);
        stripLift = sum(dF(ids,:)*liftDirection');
        ClSpan(j,k) = stripLift/(q*mesh.stripArea(j));
    end

    sourceFluxResidual(k) = abs(sum(sigma(:,k).*mesh.areas)) ...
        /(flow.speed*sum(mesh.areas));
    forces{k} = dF;
end

result.name = 'Constant source-doublet panel method';
result.alphaDeg = alpha;
result.sigma = sigma;
result.mu = mu;
result.wakeMu = mesh.wakeToBody*mu;
result.Cp = Cp;
result.surfaceVelocity = surfaceVelocity;
result.CL = CL;
result.CD = CDp;
result.Cm = Cm;
result.ClSpan = ClSpan;
result.spanY = mesh.stripY;
result.panelForces = forces;
result.matrixRcond = matrixRcond;
result.sourceFluxResidual = sourceFluxResidual;
result.mesh = mesh;
end
