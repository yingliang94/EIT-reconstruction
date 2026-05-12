function [u_bnd, bnd_nodes] = big_U_find_NtD(x, g)
% BIG_U_FIND_NtD  Forward solve and return boundary nodal potentials.
%
%   [u_bnd, bnd_nodes] = big_U_find_NtD(x, g)
%
%   Inputs:
%     x  - conductivity vector (NT x 1)
%     g  - Neumann flux at all nodes (NN x 1); only boundary values used
%
%   Outputs:
%     u_bnd     - potential at boundary nodes (nb x 1)
%     bnd_nodes - indices of boundary nodes (nb x 1)

[~, s, bnd_nodes] = CG_NtD(x, g);
u_bnd = s(bnd_nodes);

end
