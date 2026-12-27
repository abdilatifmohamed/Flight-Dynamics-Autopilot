function [K, P] = lqr_gain(A, B, Q, R)
%LQR_GAIN  Linear-quadratic regulator without the Control System Toolbox.
%
%   Minimises the integral of x'Qx + u'Ru for dx/dt = Ax + Bu with u = -Kx.
%   The Riccati equation A'P + PA - PBR^-1B'P + Q = 0 is solved from the stable
%   eigenvectors of the Hamiltonian matrix (MacFarlane-Potter method).

n = size(A, 1);
H = [A, -B*(R\B'); -Q, -A'];
[V, D] = eig(H);
stable = real(diag(D)) < 0;
if nnz(stable) ~= n
    error('lqr_gain:noSolution', 'Hamiltonian has %d stable eigenvalues, expected %d', nnz(stable), n);
end
P = real(V(n+1:end, stable)/V(1:n, stable));
P = (P + P')/2;
K = R\(B'*P);
end
