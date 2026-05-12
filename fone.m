function m = fone(x, i1, Ud1)
% FONE  Data fidelity term for one current pattern.
%
%   m = fone(x, i1, Ud1)
%
%   Inputs:
%     x   - conductivity vector (NT x 1)
%     i1  - applied current pattern (l x 1)
%     Ud1 - observed/reference electrode voltages (l x 1)
%
%   Output:
%     m   - ||U(x) - Ud1||^2

[~, s] = CG(x, i1);
U = s(end-length(i1)+1 : end);
m = norm(U - Ud1)^2;

end
