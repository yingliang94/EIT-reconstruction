function AA = CGM_NtD(x)
% CGM_NtD  Conductivity-weighted stiffness matrix for NtD sensitivity.
%
%   AA = CGM_NtD(x)
%
%   Same as CGM but without electrode dofs: returns an (NN x NN) sparse
%   matrix. Used to precompute dA/d(sigma_i) = CGM_NtD(e_i).
%
%   Input:
%     x  - conductivity perturbation vector (NT x 1)
%
%   Output:
%     AA - sparse stiffness matrix (NN x NN)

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
    error('CGM_NtD: no mesh defined for NT = %d elements.', ll);
end

node = D.node;
elem = D.elem;
NN   = size(node, 1);

val = [x, -x./2, -x./2, ...
      -x./2,  x./2, x.*0, ...
      -x./2,  x.*0, x./2];
Iu = [elem(:,1)*ones(1,3), elem(:,2)*ones(1,3), elem(:,3)*ones(1,3)];
Iv = [elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3), ...
      elem(:,1), elem(:,2), elem(:,3)];
AA = sparse(Iu, Iv, val, NN, NN);

end
