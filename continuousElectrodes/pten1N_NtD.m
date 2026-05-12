function pl = pten1N_NtD(L, a0, para)
% PTEN1N_NtD  Proximal gradient step with TV regularisation (NtD version).
%
%   pl = pten1N_NtD(L, a0, para)
%
%   1. Gradient step on data fidelity f
%   2. TV proximal step on square grid representation
%
%   Inputs:
%     L    - Lipschitz constant (step size = 1/L)
%     a0   - current conductivity (NT x 1)
%     para - regularisation weight lambda

ll = size(a0, 1);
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
    error('pten1N_NtD: no mesh defined for NT = %d.', ll);
end
NT = D.NT;
h  = sqrt(NT / 2);

% Gradient descent step on data fidelity
a0 = a0 - gradftenN_NtD(a0, para) / L;

% TV proximal step on square grid
param.weights = [para/h, para/h];
[pl, ~] = prox_tv1(trans1(a0), 1/L, param);
pl = itrans1(pl);

end
