function z = trans1(x)
% TRANS1  Reshape conductivity vector to square grid matrix.
%
%   z = trans1(x)
%
%   Maps the NT-element conductivity vector to an (n x 2n) matrix,
%   where NT = 2*n^2 (two triangles per square cell).
%
%   Input:
%     x  - conductivity vector (NT x 1), NT = 2*n^2
%
%   Output:
%     z  - conductivity matrix (n x 2n)
%
%   See also: itrans1

n = sqrt(size(x, 1) / 2);
z = reshape(x, 2*n, n)';   % equivalent to the original nested loop

end
