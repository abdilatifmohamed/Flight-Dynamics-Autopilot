function J = linearize(f, x0, c0)
%LINEARIZE  Jacobian df/dx at (x0, c0) by central differences.
n = numel(x0);
J = zeros(n);
for k = 1:n
    e = zeros(n, 1);
    e(k) = 1e-6*max(1, abs(x0(k)));
    J(:, k) = (f(x0 + e, c0) - f(x0 - e, c0))/(2*e(k));
end
end
