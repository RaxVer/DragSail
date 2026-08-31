function coe = coe_from_sv(R ,V ,mu)

eps = 1.e-10;
r = norm(R);
v = norm(V);

vr = dot(R,V)/r;

H=  cross(R,V);
h = norm(H);

incl = acos(H(3)/h);

N = cross([0 0 1],H);
n = norm(N);

if n ~= 0 
    arg = max(-1, min(1, N(1)/n));
    RA = acos(arg);
    if N(2) < 0
        RA = 2*pi- RA;
    end
else
    RA = 0;
end

E = 1/mu*((v^2- mu/r)*R- r*vr*V);
e = norm(E);

if n ~= 0
    if e > eps
        arg = max(-1, min(1, dot(N,E)/n/e));
        w = acos(arg);
        if E(3) < 0
            w = 2*pi- w;
        end
    else
        w=0;
    end
else
    w=0;
end

if e > eps
    arg = max(-1, min(1, dot(E,R)/e/r));
    TA = acos(arg);
    if vr < 0
        TA = 2*pi- TA;
    end
else
    cp = cross(N,R);
    arg = max(-1, min(1, dot(N,R)/n/r));
    if cp(3) >= 0
        TA = acos(arg);
    else
        TA = 2*pi- acos(arg);
    end
end

a=h^2/mu/(1- e^2);
coe = [h e RA incl w TA a];
end
