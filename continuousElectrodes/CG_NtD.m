function [q, s, bnd_nodes] = CG_NtD(x, g)
% CG_NtD  CG-P1 forward solver for the Neumann-to-Dirichlet map.
%
%   [q, s, bnd_nodes] = CG_NtD(x, g)
%
%   Solves:  -div(sigma * grad u) = 0       in Omega
%             sigma * d_n u       = g        on d_Omega
%             integral(u) ds      = 0        (ground, mean-zero constraint)
%
%   The Neumann data g is prescribed as a piecewise-linear function on
%   boundary edges. Its contribution enters only through the RHS:
%     b_i = integral_{d_Omega} g * phi_i ds
%   where phi_i is the P1 nodal basis function at node i.
%
%   Inputs:
%     x  - conductivity vector (NT x 1), one value per element
%     g  - Neumann flux at ALL nodes (NN x 1); only boundary entries matter.
%          Interior entries are ignored. Use find_boundary_nodes to identify
%          which nodes are on the boundary.
%
%   Outputs:
%     q          - element-averaged potential (NT x 1)
%     s          - nodal solution vector (NN x 1), mean-zero on boundary
%     bnd_nodes  - indices of boundary nodes (nb x 1)
%
%   DOF layout: purely nodal, size NN. No electrode dofs.
%   Ground:     enforced by pinning one interior node to zero (node 1,
%               assumed interior on a structured mesh).

% --- Load mesh ----------------------------------------------------------
ll = size(x, 1);
if ll == 128
    D = load('WGmesh16e38.mat');
elseif ll == 512
    D = load('WGmesh16e48.mat');
elseif ll == 2048
    D = load('WGmesh16e58.mat');
elseif ll == 8192
    D = load('WGmesh16e68.mat');
elseif ll == 32768
    D = load('WGmesh16e78.mat');
elseif ll == 3200
    D = load('trymesh48.mat');
elseif ll == 1152
    D = load('WGmesh16e24.mat');
else
    error('CG_NtD: no mesh defined for NT = %d elements.', ll);
end

node = D.node;
elem = D.elem;
edge = D.edge;
NT   = D.NT;

[NN, ~] = size(node);

% --- Identify boundary nodes --------------------------------------------
% Boundary edges appear in only one triangle; find them via edge manifold
% On structured meshes the boundary nodes are those on the domain boundary.
% We detect them as nodes appearing in boundary edges (degree-1 edges).
all_edges = sort([elem(:,1) elem(:,2); elem(:,2) elem(:,3); elem(:,1) elem(:,3)], 2);
[~, ia, ic] = unique(all_edges, 'rows');
edge_count  = accumarray(ic, 1);
bnd_edge_idx = ia(edge_count == 1);
bnd_edges    = all_edges(bnd_edge_idx, :);
bnd_nodes    = unique(bnd_edges(:));

% --- Assemble stiffness matrix (NN x NN) --------------------------------
AA = sparse(NN, NN);

val = [x, -x./2, -x./2, ...
      -x./2,  x./2, x.*0, ...
      -x./2,  x.*0, x./2];
Iu = [elem(:,1)*ones(1,3), elem(:,2)*ones(1,3), elem(:,3)*ones(1,3)];
Iv = [elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3)];
AA = sparse(Iu, Iv, val, NN, NN);

% --- Assemble RHS: b_i = integral_{d_Omega} g * phi_i ds ---------------
% On each boundary edge [n1,n2] of length h:
%   contribution to b(n1) += h/2 * (g(n1) + g(n2)/2)  -- trapezoidal rule
%   wait -- P1 mass on edge: M = h/6 * [2 1; 1 2]
%   so b(n1) += h/6*(2*g(n1)+g(n2)), b(n2) += h/6*(g(n1)+2*g(n2))
b = zeros(NN, 1);
for k = 1:size(bnd_edges, 1)
    ni = bnd_edges(k, 1);
    nj = bnd_edges(k, 2);
    h_e = norm(node(ni,:) - node(nj,:));
    b(ni) = b(ni) + h_e/6 * (2*g(ni) + g(nj));
    b(nj) = b(nj) + h_e/6 * (  g(ni) + 2*g(nj));
end

% --- Ground condition: sum(u_bnd) = 0 via H matrix ----------------------
% Mirrors CEM exactly:
%   CEM:  H(dof, NN+1:NN+l-1) = -1  encodes last electrode = -sum(others)
%   NtD:  H(dof, bnd_nodes(1:end-1)) = -1  encodes last bnd node = -sum(others)
% Reorder dofs so last boundary node sits at position dof=NN (last row of H).
nb  = length(bnd_nodes);
dof = NN;

% Identity map for all dofs except last
H = sparse(1:dof-1, 1:dof-1, ones(1,dof-1), dof, dof-1);
% Last boundary node (index bnd_nodes(end)) = -sum of other boundary nodes
% This row of H encodes the constraint, exactly as CEM does for electrodes
H(bnd_nodes(end), bnd_nodes(1:end-1)) = -1;

BB = H'*AA*H;
cc = H'*b;
ss = BB \ cc;

s = zeros(NN, 1);
s(1:dof-1) = ss;
% Recover constrained dof: last boundary node
for n = 1:nb-1
    s(bnd_nodes(end)) = s(bnd_nodes(end)) - ss(bnd_nodes(n));
end

% --- Element-averaged potential -----------------------------------------
q = (s(elem(:,1)) + s(elem(:,2)) + s(elem(:,3))) / 3;

end
