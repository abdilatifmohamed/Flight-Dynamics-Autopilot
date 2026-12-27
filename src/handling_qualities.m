function hq = handling_qualities(m, n_alpha)
%HANDLING_QUALITIES  Level 1 checks of MIL-F-8785C for a Class I airplane, Category B (cruise).
%
%   n_alpha (optional) is the load factor per radian of angle of attack; with it
%   the Control Anticipation Parameter CAP = wn_sp^2/n_alpha is checked too.
%   Returns a struct array with fields name, value, rule and pass.

hq = struct('name', {}, 'value', {}, 'rule', {}, 'pass', {});
add('short period damping',        m.short_period.zeta, '0.30 <= zeta <= 2.0', ...
    m.short_period.zeta >= 0.30 && m.short_period.zeta <= 2.0);
if nargin > 1
    cap = m.short_period.wn^2/n_alpha;
    add('CAP [1/(g s^2)]', cap, '0.085 <= CAP <= 3.6', cap >= 0.085 && cap <= 3.6);
end
add('phugoid damping',             m.phugoid.zeta,      'zeta >= 0.04', m.phugoid.zeta >= 0.04);
add('Dutch roll damping',          m.dutch_roll.zeta,   'zeta >= 0.08', m.dutch_roll.zeta >= 0.08);
add('Dutch roll zeta*wn [rad/s]',  m.dutch_roll.zeta*m.dutch_roll.wn, 'zeta*wn >= 0.15', ...
    m.dutch_roll.zeta*m.dutch_roll.wn >= 0.15);
add('Dutch roll frequency [rad/s]', m.dutch_roll.wn,    'wn >= 0.4', m.dutch_roll.wn >= 0.4);
add('roll time constant [s]',      m.roll.tau,          'tau <= 1.4 s', m.roll.tau <= 1.4);
if real(m.spiral.lambda) < 0
    add('spiral mode', m.spiral.t_half, 'stable (time to half shown)', true);
else
    add('spiral time to double [s]', m.spiral.t_half, 't2 >= 20 s', m.spiral.t_half >= 20);
end

    function add(name, value, rule, pass)
        hq(end+1) = struct('name', name, 'value', value, 'rule', rule, 'pass', pass);
    end
end
