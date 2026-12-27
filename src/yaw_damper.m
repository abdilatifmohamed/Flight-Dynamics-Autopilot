function r = yaw_damper(a, k, gains)
%YAW_DAMPER  Yaw-rate feedback to the rudder through a washout filter.
%
%   dr = k * r_w, with r_w the yaw rate passed through s/(s + 1/tau), tau = 1 s,
%   so steady turns are not opposed. On the Navion positive rudder yaws the nose
%   left (N_dr < 0), so positive k adds yaw damping.
%   States x = [beta p r phi xw], with dxw/dt = r - xw/tau and r_w = r - xw/tau.
%
%   Returns the root locus over the gains and the response to a 1 s rudder pulse.

if nargin < 2, k = 0.5; end
if nargin < 3, gains = linspace(0, 3, 301); end
[A, B] = lateral(a);
tau = 1.0;
r.k = k;  r.tau = tau;  r.gains = gains;

r.locus = zeros(5, numel(gains));
for i = 1:numel(gains)
    r.locus(:, i) = eig(closed_loop(gains(i)));
end
ev = eig(closed_loop(k));
r.dutch_roll = ev(imag(ev) > 0.3);
r.zeta = -real(r.dutch_roll)/abs(r.dutch_roll);
r.wn = abs(r.dutch_roll);

r.t = (0:0.01:15).';
pulse = @(t) (t >= 1 && t <= 2)*5*pi/180;          % 5 deg rudder pulse
for kk = [0, k]
    Acl = closed_loop(kk);
    f = @(t, x) Acl*x + [B(:, 2); 0]*pulse(t);
    X = rk4(f, r.t, zeros(5, 1));
    if kk == 0, r.off = X; else, r.on = X; end
end

    function Acl = closed_loop(gain)
        Acl = zeros(5);
        Acl(1:4, 1:4) = A;
        Acl(5, 3) = 1;   Acl(5, 5) = -1/tau;                 % washout state
        Acl(1:4, 3) = Acl(1:4, 3) + gain*B(:, 2);           % dr = k*(r - xw/tau)
        Acl(1:4, 5) = Acl(1:4, 5) - gain*B(:, 2)/tau;
    end
end
