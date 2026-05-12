function n = norm_tv1(x, wx, wy)
% NORM_TV1  Wrapper around UNLocBoX norm_tv for use in g1.
%
%   n = norm_tv1(x, wx, wy)
%
%   Computes anisotropic TV norm with separate x/y weights.

n = norm_tv(x, wx, wy);

end
