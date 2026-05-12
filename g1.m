function s = g1(x, para)
% G1  Anisotropic total variation regularisation term.
%
%   s = g1(x, para)
%
%   Inputs:
%     x    - conductivity vector (NT x 1)
%     para - regularisation weight lambda
%
%   Output:
%     s    - lambda/h * TV(x), where h = sqrt(NT/2) is the grid size
%
%   Requires: trans1.m, norm_tv1.m (e.g. from UNLocBoX toolbox)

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
    error('g1: no mesh defined for NT = %d.', ll);
end
NT = D.NT;

h = sqrt(NT / 2);          % grid spacing denominator
e = trans1(x);             % reshape NT-vector to (h x 2h) matrix
s = norm_tv1(e, para/h, para/h);   % weighted anisotropic TV norm

end
