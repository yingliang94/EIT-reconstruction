function [sol, info] = prox_tv1(x, gamma, param)
% PROX_TV1  Wrapper around UNLocBoX prox_tv for use in pten1N.
%
%   [sol, info] = prox_tv1(x, gamma, param)
%
%   param.weights = [wx, wy]  sets anisotropic TV weights.

[sol, info] = prox_tv(x, gamma, param);

end
