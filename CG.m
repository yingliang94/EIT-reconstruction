function [q, s] = CG(x, I1)
% CG  Assemble and solve the CG-P1 forward problem (Complete Electrode Model).
%
%   [q, s] = CG(x, I1)
%
%   Inputs:
%     x   - conductivity vector (NT x 1), one value per element
%     I1  - applied current pattern (l x 1), one value per electrode
%
%   Outputs:
%     q   - element-averaged potential (NT x 1)
%     s   - full solution vector (NN+l x 1):
%             s(1:NN)       = nodal potentials
%             s(NN+1:NN+l)  = electrode voltages U_k
%
%   DOF layout:  [node dofs (1..NN) | electrode dofs (NN+1..NN+l)]
%   Constraint:  sum(U_k) = 0  (enforced via H reduction)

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
    error('CG: no mesh defined for NT = %d elements.', ll);
end

node     = D.node;
elem     = D.elem;
LE       = D.LE;
edge     = D.edge;
NT       = D.NT;
l        = D.l;

% --- Sizes --------------------------------------------------------------
[NN, ~] = size(node);
dof     = NN + l;

% Contact impedances: unit by default (z_k = 1 for all electrodes)
z_contact = ones(1, l);

% --- Element geometry ---------------------------------------------------
n1 = elem(:,1);  n2 = elem(:,2);  n3 = elem(:,3);
x1 = node(n1,1); y1 = node(n1,2);
x2 = node(n2,1); y2 = node(n2,2);
x3 = node(n3,1); y3 = node(n3,2);

% --- Assemble stiffness matrix ------------------------------------------
AA = sparse(dof, dof);
b  = sparse(dof, 1);

% (grad u, grad v) on each element — P1 stiffness, scaled by conductivity x
val = [x, -x./2, -x./2, ...
      -x./2,  x./2, x.*0, ...
      -x./2,  x.*0, x./2];
Iu = [elem(:,1)*ones(1,3), elem(:,2)*ones(1,3), elem(:,3)*ones(1,3)];
Iv = [elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3)];
AA = AA + sparse(Iu, Iv, val, dof, dof);

% --- Electrode terms  z_k^{-1} <u_b - U_k, v_b - V_k>_{e_k} -----------
nLE = size(LE, 1);

% <u_b, v_b>  (boundary node x boundary node)
Iv_b  = edge(LE(:,4), 1);
Iv_b  = max(Iv_b, 0);
val_b = zeros(1, nLE);
for i = 1:nLE
    val_b(i) = (1/z_contact(LE(i,5))) * norm(node(LE(i,1),:) - node(LE(i,2),:));
end
AA = AA + sparse(Iv_b, Iv_b, val_b, dof, dof);

% <U_k, v_b> and <u_b, V_k>  (electrode dof x boundary node, symmetric)
IU_e  = NN + LE(:,5);
Iv_b2 = edge(LE(:,4), 1);
val_e = zeros(1, nLE);
for i = 1:nLE
    val_e(i) = (1/z_contact(LE(i,5))) * norm(node(LE(i,1),:) - node(LE(i,2),:));
end
AA = AA + sparse([IU_e; Iv_b2], [Iv_b2; IU_e], -[val_e(:); val_e(:)], dof, dof);

% <U_k, V_k>  (electrode dof x electrode dof)
IU_diag  = (NN + (1:l))';
val_diag = zeros(l, 1);
for i = 1:l
    % Electrode contact term: (|e_k| / z_k) * U_k * V_k
    % |e_k| is summed over all sub-edges belonging to electrode i
    idx = find(LE(:,5) == i);
    len_ek = sum(arrayfun(@(r) norm(node(LE(r,1),:) - node(LE(r,2),:)), idx));
    val_diag(i) = len_ek / z_contact(i);
end
AA = AA + sparse(IU_diag, IU_diag, val_diag, dof, dof);

% --- RHS: applied current I1 on electrode dofs --------------------------
b = b + sparse(NN + (1:l)', ones(l,1), I1(:), dof, 1);

% --- Enforce sum(U_k) = 0 via constraint matrix H -----------------------
% Reduce system from dof to dof-1 by encoding last electrode dof as
% U_l = -U_1 - U_2 - ... - U_{l-1}
H      = sparse(1:dof-1, 1:dof-1, ones(1, dof-1), dof, dof-1);
H(dof, NN+1:NN+l-1) = -1;

BB = H' * AA * H;
c  = H' * b;
ss = BB \ c;

s = sparse(dof, 1);
s(1:dof-1) = ss;
for n = 1:l-1
    s(dof) = s(dof) - ss(NN+n);
end

% --- Element-averaged potential -----------------------------------------
q = (s(elem(:,1)) + s(elem(:,2)) + s(elem(:,3))) / 3;

end
