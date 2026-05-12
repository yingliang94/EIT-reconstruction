function s = Qten1N(L, x, y, para)
% QTEN1N  Quadratic surrogate (majorant) used in FISTA backtracking.
%
%   s = Qten1N(L, x, y, para)
%
%   Q_L(x, y) = f(y) + <grad f(y), x-y> + (L/2)||x-y||^2 + g(x)
%
%   Inputs:
%     L    - Lipschitz constant candidate
%     x    - candidate next iterate (NT x 1)
%     y    - current momentum point (NT x 1)
%     para - regularisation weight lambda

s = ften(y) + (x - y)' * gradftenN(y, para) ...
    + (L/2) * norm(x - y)^2 ...
    + g1(x, para);

end
