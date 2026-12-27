function X = rk4(f, t, x0)
%RK4  Fixed-step fourth-order Runge-Kutta. Returns one row per time in t.

X = zeros(numel(t), numel(x0));
X(1, :) = x0(:).';
for i = 1:numel(t) - 1
    h  = t(i+1) - t(i);
    x  = X(i, :).';
    k1 = f(t(i),       x);
    k2 = f(t(i) + h/2, x + h/2*k1);
    k3 = f(t(i) + h/2, x + h/2*k2);
    k4 = f(t(i) + h,   x + h*k3);
    X(i+1, :) = (x + h/6*(k1 + 2*k2 + 2*k3 + k4)).';
end
end
