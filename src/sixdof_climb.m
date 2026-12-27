function r = sixdof_climb(a, K, h_cmd, t)
%SIXDOF_CLIMB  Fly the linear altitude-hold gains K on the nonlinear 6-DOF model.
%
%   Same command filter (5 s) and elevator limit (+-20 deg about trim) as
%   altitude_hold. Thrust stays at its trim value. Returns time histories of
%   altitude, speed, angle of attack and elevator.

[f, x0, c0] = sixdof(a);
de_max = 20*pi/180;
tf = 5;
X = rk4(@climb_rhs, t, [x0; 0; 0]);                 % + integral state and filtered command

r.t = t;
r.h = X(:, 12);
r.speed = sqrt(sum(X(:, 1:3).^2, 2));
r.alpha = atan2(X(:, 3), X(:, 1));
r.de = zeros(numel(t), 1);
for i = 1:numel(t)
    r.de(i) = elevator(X(i, :).');
end
r.trim.alpha = atan2(x0(3), x0(1));
r.trim.de = c0(1);
r.trim.thrust = c0(4);

    function de = elevator(x)
        e = [x(1) - x0(1); x(3) - x0(3); x(5); x(8) - x0(8); x(12) - x(14); x(13)];
        de = c0(1) + min(max(-K*e, -de_max), de_max);
    end

    function dx = climb_rhs(~, x)
        c = c0;  c(1) = elevator(x);
        dx = [f(x(1:12), c); x(12) - x(14); (h_cmd - x(14))/tf];
    end
end
