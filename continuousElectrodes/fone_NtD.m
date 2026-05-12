function m = fone_NtD(x, g, Ud1)
% FONE_NtD  Data fidelity for one Neumann pattern.
%
%   m = fone_NtD(x, g, Ud1)
%
%   Computes  ||u_bnd(x, g) - Ud1||^2
%   where u_bnd are the boundary nodal potentials from the NtD forward solve.
%
%   Inputs:
%     x   - conductivity vector (NT x 1)
%     g   - Neumann flux at all nodes (NN x 1)
%     Ud1 - observed boundary potentials (nb x 1)

[u_bnd, ~] = big_U_find_NtD(x, g);
m = norm(u_bnd - Ud1)^2;

end
