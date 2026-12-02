function result = solveVLM(mesh,flow,options)
%SOLVEVLM Steady incompressible horseshoe-vortex lattice solution.

np = size(mesh.control,1);
forceVelocityInfluence = zeros(np,np,3);
A = zeros(np,np);

fprintf('Building VLM influence matrix (%d x %d)...\n',np,np);
for i = 1:np
    for j = 1:np
        v = vlmsd.horseshoeVelocity(mesh.control(i,:),mesh.boundA(j,:), ...
                                    mesh.boundB(j,:),options.coreRadius);
        A(i,j) = dot(v,mesh.normal(i,:));

        forcePoint = 0.5*(mesh.boundA(i,:)+mesh.boundB(i,:));
        if i == j
            % Principal-value self influence: omit the singular bound
            % segment but retain both trailing legs.
            vf = vlmsd.semiInfiniteVortexVelocity(forcePoint,mesh.boundB(j,:), ...
                    [1,0,0],options.coreRadius) ...
                -vlmsd.semiInfiniteVortexVelocity(forcePoint,mesh.boundA(j,:), ...
                    [1,0,0],options.coreRadius);
        else
            vf = vlmsd.horseshoeVelocity(forcePoint,mesh.boundA(j,:), ...
                                         mesh.boundB(j,:),options.coreRadius);
        end
        forceVelocityInfluence(i,j,:) = reshape(vf,1,1,3);
    end
end

alpha = flow.alphaDeg(:)';
na = numel(alpha);
Vinf = zeros(na,3);
rhs = zeros(np,na);
for k = 1:na
    Vinf(k,:) = flow.speed*[cosd(alpha(k)),0,sind(alpha(k))];
    rhs(:,k) = -mesh.normal*Vinf(k,:)';
end

Gamma = A\rhs;
CL = zeros(1,na); CDi = zeros(1,na); Cm = zeros(1,na);
ClSpan = zeros(numel(mesh.stripY),na);
forces = cell(na,1);

for k = 1:na
    localVelocity = repmat(Vinf(k,:),np,1);
    for component = 1:3
        localVelocity(:,component) = localVelocity(:,component) ...
            +squeeze(forceVelocityInfluence(:,:,component))*Gamma(:,k);
    end

    dF = zeros(np,3);
    for i = 1:np
        dl = mesh.boundB(i,:)-mesh.boundA(i,:);
        dF(i,:) = flow.rho*Gamma(i,k)*cross(localVelocity(i,:),dl);
    end

    q = 0.5*flow.rho*flow.speed^2;
    dragDirection = Vinf(k,:)/flow.speed;
    liftDirection = [-sind(alpha(k)),0,cosd(alpha(k))];
    F = sum(dF,1);
    CL(k) = dot(F,liftDirection)/(q*mesh.referenceArea);
    CDi(k) = dot(F,dragDirection)/(q*mesh.referenceArea);

    moment = [0,0,0];
    for i = 1:np
        forcePoint = 0.5*(mesh.boundA(i,:)+mesh.boundB(i,:));
        moment = moment+cross(forcePoint-mesh.momentReference,dF(i,:));
    end
    Cm(k) = moment(2)/(q*mesh.referenceArea*mesh.meanAerodynamicChord);

    for j = 1:numel(mesh.stripY)
        ids = mesh.spanIndex==j;
        stripLift = sum(dF(ids,:)*liftDirection');
        ClSpan(j,k) = stripLift/(q*mesh.stripArea(j));
    end
    forces{k} = dF;
end

result.name = 'Vortex lattice method';
result.alphaDeg = alpha;
result.Gamma = Gamma;
result.CL = CL;
result.CD = CDi;
result.Cm = Cm;
result.ClSpan = ClSpan;
result.spanY = mesh.stripY;
result.panelForces = forces;
result.matrixRcond = rcond(A);
result.mesh = mesh;
end
