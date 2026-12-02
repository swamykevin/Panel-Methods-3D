function velocity = horseshoeVelocity(point,A,B,coreRadius)
%HORSESHOEVELOCITY Unit horseshoe with a bound A->B segment and +x wake.

wakeDirection = [1,0,0];
velocity = vlmsd.finiteVortexVelocity(point,A,B,coreRadius) ...
    +vlmsd.semiInfiniteVortexVelocity(point,B,wakeDirection,coreRadius) ...
    -vlmsd.semiInfiniteVortexVelocity(point,A,wakeDirection,coreRadius);
end
