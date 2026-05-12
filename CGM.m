function AA = CGM(x)
% CGM  Assemble the conductivity-weighted stiffness matrix for sensitivity.
%
%   AA = CGM(x)
%
%   Inputs:
%     x   - conductivity perturbation vector (NT x 1), e.g. a unit basis vector
%
%   Output:
%     AA  - sparse stiffness matrix (dof x dof), dof = NN + l
%
%   Used in FISTAtenAD1N to precompute sensitivity matrices sparse_i = CGM(e_i).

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
elseif ll == 3200
    D = load('trymesh48.mat');
elseif ll == 1152
    D = load('WGmesh16e24.mat');
else
    error('CGM: no mesh defined for NT = %d elements.', ll);
end

node = D.node;
elem = D.elem;
NT   = D.NT;
l    = D.l;

NN  = size(node, 1);
dof = NN + l;

AA = sparse(dof, dof);

% --- P1 stiffness, scaled by x (conductivity perturbation) -------------
val = [x, -x./2, -x./2, ...
      -x./2,  x./2, x.*0, ...
      -x./2,  x.*0, x./2];
Iu = [elem(:,1)*ones(1,3), elem(:,2)*ones(1,3), elem(:,3)*ones(1,3)];
Iv = [elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3)];
AA = AA + sparse(Iu, Iv, val, dof, dof);

end
