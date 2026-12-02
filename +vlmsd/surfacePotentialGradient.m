function [velocity,Cp] = surfacePotentialGradient(mesh,mu,Vinf,nNeighbours)
%SURFACEPOTENTIALGRADIENT Recover tangential velocity from panel doublets.
% Constant-panel doublet values are differentiated with a weighted local
% least-squares fit using neighbours on the same connected surface patch.

np = numel(mu);
velocity = zeros(np,3);
Cp = zeros(np,1);
U = norm(Vinf);

for i = 1:np
    n = mesh.normals(i,:);
    ids = find(mesh.component==mesh.component(i));
    ids(ids==i) = [];
    if isempty(ids)
        v = Vinf-dot(Vinf,n)*n;
        velocity(i,:) = v;
        Cp(i) = 1-dot(v,v)/U^2;
        continue
    end

    displacement = mesh.centroids(ids,:)-mesh.centroids(i,:);
    distance = sqrt(sum(displacement.^2,2));
    [~,order] = sort(distance,'ascend');
    ids = ids(order(1:min(nNeighbours,numel(order))));
    displacement = mesh.centroids(ids,:)-mesh.centroids(i,:);
    distance = sqrt(sum(displacement.^2,2));

    t1 = [1,0,0]-dot([1,0,0],n)*n;
    if norm(t1) < 1.0e-8
        t1 = [0,1,0]-dot([0,1,0],n)*n;
    end
    t1 = t1/norm(t1);
    t2 = cross(n,t1); t2 = t2/norm(t2);

    X = [displacement*t1',displacement*t2'];
    dmu = mu(ids)-mu(i);
    weights = 1./max(distance.^2,1.0e-14);
    Xw = X.*sqrt(weights);
    yw = dmu.*sqrt(weights);
    regularisation = 1.0e-12*max(trace(Xw'*Xw),1);
    gradient2D = (Xw'*Xw+regularisation*eye(2))\(Xw'*yw);
    gradient = gradient2D(1)*t1+gradient2D(2)*t2;

    v = Vinf+gradient;
    v = v-dot(v,n)*n; % enforce the boundary condition after differentiation
    velocity(i,:) = v;
    Cp(i) = 1-dot(v,v)/U^2;
end
end
