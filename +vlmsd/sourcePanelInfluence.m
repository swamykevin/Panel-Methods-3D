function B = sourcePanelInfluence(fieldPoint,vertices,quadOrder,isSelf)
%SOURCEPANELINFLUENCE Constant-source potential coefficient.
% B = (1/4pi)*integral_panel(1/r)dS.  A Duffy transformation is used so
% the integrable 1/r self singularity is handled without an arbitrary core.

[g,w] = vlmsd.gaussLegendre01(quadOrder);
integralValue = 0;

if isSelf
    % Treat the polygon as a fan from its collocation point.  With
    % q=P+u*d(v), the u in the area Jacobian cancels the 1/u singularity.
    A = fieldPoint;
    nv = size(vertices,1);
    for k = 1:nv
        Bv = vertices(k,:);
        Cv = vertices(mod(k,nv)+1,:);
        e1 = Bv-A;
        e2 = Cv-A;
        jac0 = norm(cross(e1,e2));
        if jac0 <= eps, continue; end
        for iv = 1:numel(g)
            d = (1-g(iv))*e1+g(iv)*e2;
            integralValue = integralValue+w(iv)*jac0/max(norm(d),realmin);
        end
    end
else
    % Fan triangulation from vertex 1; tensor-product Duffy quadrature.
    A = vertices(1,:);
    for k = 2:size(vertices,1)-1
        e1 = vertices(k,:)-A;
        e2 = vertices(k+1,:)-A;
        jac0 = norm(cross(e1,e2));
        if jac0 <= eps, continue; end
        for iu = 1:numel(g)
            u = g(iu);
            for iv = 1:numel(g)
                v = g(iv);
                q = A+u*((1-v)*e1+v*e2);
                r = norm(fieldPoint-q);
                integralValue = integralValue+w(iu)*w(iv)*jac0*u/max(r,realmin);
            end
        end
    end
end

B = integralValue/(4*pi);
end
