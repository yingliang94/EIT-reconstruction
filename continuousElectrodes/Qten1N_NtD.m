function s = Qten1N_NtD(L, x, y, para)
% QTEN1N_NtD  Quadratic surrogate for FISTA backtracking (NtD version).
%
%   s = Qten1N_NtD(L, x, y, para)
%
%   Q_L(x,y) = f(y) + <grad f(y), x-y> + (L/2)||x-y||^2 + g(x)

s = ften_NtD(y) + (x - y)' * gradftenN_NtD(y, para) ...
    + (L/2) * norm(x - y)^2 ...
    + g1(x, para);

end
