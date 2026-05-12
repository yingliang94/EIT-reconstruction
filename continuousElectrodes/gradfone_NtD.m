function zz = gradfone_NtD(x, g, Ud1, para, Data)
% GRADFONE_NtD  Adjoint gradient of data fidelity for one Neumann pattern.
%
%   zz = gradfone_NtD(x, g, Ud1, para, Data)
%
%   Adjoint method:
%     1. Forward solve:  s1 = CG_NtD(sigma, g)          (state)
%     2. Residual:       r  = u_bnd - Ud1               (boundary mismatch)
%     3. Adjoint solve:  s2 = CG_NtD(sigma, g_adj)      (adjoint)
%                        where g_adj is zero in interior, r on boundary
%     4. Sensitivity:    grad_i f = -2 * s1' * dA/dsigma_i * s2
%
%   Inputs:
%     x    - conductivity vector (NT x 1)
%     g    - Neumann flux at all nodes (NN x 1)
%     Ud1  - observed boundary potentials (nb x 1)
%     para - regularisation parameter (identifies the .mat file)
%     Data - struct with precomputed sparse_1 .. sparse_NT
%
%   Output:
%     zz   - gradient vector (NT x 1)

ll = size(x, 1);
if ll == 128
    D = load('WGmesh16e38.mat');
elseif ll == 512
    D = load('WGmesh16e48.mat');
elseif ll == 2048
    D = load('WGmesh16e58.mat');
elseif ll == 8192
    D = load('WGmesh16e68.mat');
elseif ll == 3200
    D = load('trymesh48.mat');
elseif ll == 1152
    D = load('WGmesh16e24.mat');
else
    error('gradfone_NtD: no mesh defined for NT = %d.', ll);
end
NT = D.NT;

% Forward solve
[~, s1, bnd_nodes] = CG_NtD(x, g);
u_bnd = s1(bnd_nodes);
residual = u_bnd - Ud1;

% Adjoint RHS: residual placed on boundary nodes, zero elsewhere
NN = size(D.node, 1);
g_adj = zeros(NN, 1);
g_adj(bnd_nodes) = residual;

% Adjoint solve (same operator, different RHS)
[~, s2] = CG_NtD(x, g_adj);

% Sensitivity via precomputed dA/dsigma_i matrices
zz = zeros(NT, 1);
for i = 1:NT
    SS = Data.(['sparse_' num2str(i)]);
    zz(i) = -2 * s1' * SS * s2;
end

end
