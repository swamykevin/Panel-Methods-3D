function [x,w] = gaussLegendre01(n)
%GAUSSLEGENDRE01 Gauss-Legendre nodes and weights on [0,1].

persistent cachedN cachedX cachedW
if ~isempty(cachedN) && cachedN==n
    x = cachedX;
    w = cachedW;
    return
end

if n < 1 || n ~= floor(n)
    error('vlmsd:QuadratureOrder','Quadrature order must be a positive integer.');
end
if n == 1
    x = 0.5; w = 1.0; return
end

k = (1:n-1)';
beta = k./sqrt(4*k.^2-1);
J = diag(beta,1)+diag(beta,-1);
[V,D] = eig(J);
[x,order] = sort(diag(D));
V = V(:,order);
x = 0.5*(x+1);
w = (V(1,:).^2)';
cachedN = n;
cachedX = x;
cachedW = w;
end
