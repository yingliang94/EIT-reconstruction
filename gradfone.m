function zz = gradfone(x, i1, Ud1, para, Data)
% GRADFONE  Gradient of data fidelity for one current pattern.
%
%   zz = gradfone(x, i1, Ud1, para, Data)
%
%   Computes d/d(sigma) ||U(sigma) - Ud1||^2 via the adjoint method:
%     grad_i f = -2 * s1' * (dA/d sigma_i) * s2
%   where s1 is the forward solution and s2 is the adjoint solution
%   driven by the voltage residual (U - Ud1).
%
%   Inputs:
%     x    - conductivity vector (NT x 1)
%     i1   - applied current pattern (l x 1)
%     Ud1  - observed electrode voltages (l x 1)
%     para - regularisation parameter (used only to identify the mat file)
%     Data - struct loaded from test_<para>.mat, containing sparse_1..sparse_NT
%
%   Output:
%     zz   - gradient vector (NT x 1)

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
    error('gradfone: no mesh defined for NT = %d.', ll);
end
NT = D.NT;
l  = D.l;

% Forward solve: state s1
[~, s1] = CG(x, i1);
U = s1(end-l+1 : end);

% Adjoint solve: driven by voltage residual (U - Ud1) as RHS current
[~, s2] = CG(x, U - Ud1);

% Sensitivity: grad_i f = -2 * s1' * (dA/dsigma_i) * s2
zz = zeros(NT, 1);
for i = 1:NT
    SS = Data.(['sparse_' num2str(i)]);
    zz(i) = -2 * s1' * SS * s2;
end

end
