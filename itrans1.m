function y = itrans1(x)
% ITRANS1  Reshape square grid matrix back to conductivity vector.
%
%   y = itrans1(x)
%
%   Inverse of trans1: maps an (n x 2n) matrix back to an NT-vector,
%   where NT = 2*n^2.
%
%   Input:
%     x  - conductivity matrix (n x 2n)
%
%   Output:
%     y  - conductivity vector (NT x 1)
%
%   See also: trans1

y = reshape(x', [], 1);   % equivalent to the original nested loop

end
