function velocity = semiInfiniteVortexVelocity(point,A,direction,coreRadius)
%SEMIINFINITEVORTEXVELOCITY Unit vortex from A to positive infinity.

e = direction/norm(direction);
r = point-A;
perp = cross(e,r);
perp2 = dot(perp,perp);
rr = norm(r);

if perp2 <= coreRadius^2 || rr <= coreRadius
    velocity = [0,0,0];
    return
end

velocity = (1/(4*pi))*perp/perp2*(1+dot(e,r)/rr);
end
