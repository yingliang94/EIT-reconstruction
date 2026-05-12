function u = big_U_find(x, I1)
% BIG_U_FIND  Solve CG forward problem and return electrode voltages.
%
%   u = big_U_find(x, I1)
%
%   Inputs:
%     x   - conductivity vector (NT x 1)
%     I1  - applied current pattern (l x 1)
%
%   Output:
%     u   - simulated electrode voltages (l x 1)

[~, s] = CG(x, I1);
u = s(end-length(I1)+1 : end);

end
