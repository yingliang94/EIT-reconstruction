function pl = pten1N(L, a0, para)
% PTEN1N  Proximal gradient step with TV regularisation.
%
%   pl = pten1N(L, a0, para)
%
%   Computes:
%     1. Gradient descent step on f:  a0 <- a0 - (1/L) * grad f(a0)
%     2. Proximal step for TV:        pl = prox_{(1/L)*g}(a0)
%
%   The TV proximal operator is applied on the square (h x 2h) grid
%   representation of the conductivity, then mapped back.
%
%   Inputs:
%     L    - Lipschitz constant (step size = 1/L)
%     a0   - current conductivity iterate (NT x 1)
%     para - regularisation weight lambda
%
%   Output:
%     pl   - updated conductivity (NT x 1)
%
%   Requires: gradftenN, trans1, itrans1, prox_tv1 (e.g. UNLocBoX)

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
    error('pten1N: no mesh defined for NT = %d.', ll);
end
NT = D.NT;

h = sqrt(NT / 2);

% Gradient descent step on data fidelity
a0 = a0 - gradftenN(a0, para) / L;

% TV proximal step on square grid
param.weights = [para/h, para/h];
[pl, ~] = prox_tv1(trans1(a0), 1/L, param);
pl = itrans1(pl);

end
