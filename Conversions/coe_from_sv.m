function coe = coe_from_sv(R, V, mu)

eps_val = 1.e-10;
r = norm(R);
v = norm(V);

vr = dot(R,V)/r;

H = cross(R,V);
h = norm(H);

incl = acos(max(-1.0, min(1.0, H(3)/h)));

N = cross([0 0 1], H);
n = norm(N);

if n ~= 0 
    RA = acos(max(-1.0, min(1.0, N(1)/n)));
    if N(2) < 0
        RA = 2*pi - RA;
    end
else
    RA = 0;
end

E = (1/mu)*((v^2 - mu/r)*R - r*vr*V);
e = norm(E);

if n ~= 0
    if e > eps_val
        w = acos(max(-1.0, min(1.0, dot(N,E)/(n*e))));
        if E(3) < 0
            w = 2*pi - w;
        end
    else
        w = 0;
    end
else
    w = 0;
end

if e > eps_val
    TA = acos(max(-1.0, min(1.0, dot(E,R)/(e*r))));
    if vr < 0
        TA = 2*pi - TA;
    end
else
    cp = cross(N,R);
    if cp(3) >= 0
        TA = acos(max(-1.0, min(1.0, dot(N,R)/(n*r))));
    else
        TA = 2*pi - acos(max(-1.0, min(1.0, dot(N,R)/(n*r))));
    end
end

a = h^2 / mu / (1 - e^2);
coe = [h e RA incl w TA a];
end
