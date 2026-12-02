function velocity = finiteVortexVelocity(point,A,B,coreRadius)
%FINITEVORTEXVELOCITY Velocity induced by a unit-strength finite vortex.

r1 = point-A;
r2 = point-B;
r0 = B-A;
cr = cross(r1,r2);
cr2 = dot(cr,cr);

if cr2 <= coreRadius^2 || norm(r1) <= coreRadius || norm(r2) <= coreRadius
    velocity = [0,0,0];
    return
end

factor = dot(r0,r1/norm(r1)-r2/norm(r2));
velocity = (1/(4*pi))*cr/cr2*factor;
end
