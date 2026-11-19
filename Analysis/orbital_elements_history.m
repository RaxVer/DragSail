% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
function coe = orbital_elements_history(state, mu)
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%{
    Computes the complete orbital element history from a propagated
    spacecraft state history using vectorized array math.

    Inputs
    ------
    state       Nx6 (or Nx14) propagated state matrix
    mu          Gravitational parameter (km^3/s^2)

    Output
    ------
    coe         Nx6 orbital element history:
                1   Semi-major Axis (km)
                2   Eccentricity
                3   Inclination (deg)
                4   RAAN (deg)
                5   Argument of Perigee (deg)
                6   True Anomaly (deg)
%}
% ------------------------------------------------------------------------

eps_val = 1e-10;

R = state(:, 1:3);
V = state(:, 4:6);

r = sqrt(sum(R.^2, 2));
v2 = sum(V.^2, 2);
vr = sum(R .* V, 2) ./ r;

% Specific angular momentum H = R x V
H = [R(:,2).*V(:,3) - R(:,3).*V(:,2), ...
     R(:,3).*V(:,1) - R(:,1).*V(:,3), ...
     R(:,1).*V(:,2) - R(:,2).*V(:,1)];
h = sqrt(sum(H.^2, 2));

% Inclination
incl = acos(max(-1.0, min(1.0, H(:,3) ./ h)));

% Node vector N = [0 0 1] x H = [-Hy, Hx, 0]
N_vec = [-H(:,2), H(:,1), zeros(size(R,1), 1)];
n = hypot(N_vec(:,1), N_vec(:,2));

% RAAN
RA = zeros(size(r));
nz_n = (n > 0);
RA(nz_n) = acos(max(-1.0, min(1.0, N_vec(nz_n, 1) ./ n(nz_n))));
neg_ny = nz_n & (N_vec(:,2) < 0);
RA(neg_ny) = 2*pi - RA(neg_ny);

% Eccentricity vector E
E = (1 / mu) * ((v2 - mu ./ r) .* R - (r .* vr) .* V);
e = sqrt(sum(E.^2, 2));

% Argument of Perigee (w)
w = zeros(size(r));
valid_w = nz_n & (e > eps_val);
dot_NE = sum(N_vec(valid_w, :) .* E(valid_w, :), 2);
w(valid_w) = acos(max(-1.0, min(1.0, dot_NE ./ (n(valid_w) .* e(valid_w)))));
neg_ez = valid_w & (E(:,3) < 0);
w(neg_ez) = 2*pi - w(neg_ez);

% True Anomaly (TA)
TA = zeros(size(r));
ellip = (e > eps_val);
if any(ellip)
    dot_ER = sum(E(ellip, :) .* R(ellip, :), 2);
    TA(ellip) = acos(max(-1.0, min(1.0, dot_ER ./ (e(ellip) .* r(ellip)))));
    neg_vr = ellip & (vr < 0);
    TA(neg_vr) = 2*pi - TA(neg_vr);
end
circ = ~ellip & nz_n;
if any(circ)
    dot_NR = sum(N_vec(circ, :) .* R(circ, :), 2);
    ta_c = acos(max(-1.0, min(1.0, dot_NR ./ (n(circ) .* r(circ)))));
    cp_z = N_vec(circ,1).*R(circ,2) - N_vec(circ,2).*R(circ,1);
    ta_c(cp_z < 0) = 2*pi - ta_c(cp_z < 0);
    TA(circ) = ta_c;
end

% Semi-major axis (a)
a = (h.^2 ./ mu) ./ (1.0 - e.^2);

coe = [a, e, rad2deg(incl), rad2deg(RA), rad2deg(w), rad2deg(TA)];

end
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
