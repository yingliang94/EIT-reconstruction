function b = convert_mesh(a)
% CONVERT_MESH  Prolongate conductivity from coarse to fine mesh (x4 refinement).
%
%   b = convert_mesh(a)
%
%   Each coarse element maps to 4 fine elements (uniform refinement).
%   Coarse mesh has NT = 2*l^2 elements; fine mesh has NT_fine = 4*NT.
%
%   Input:
%     a  - coarse conductivity vector (NT x 1)
%
%   Output:
%     b  - fine conductivity vector (4*NT x 1)
%
%   Used in forjumps_CG to initialise the next mesh level.

ss = size(a, 1);
l  = sqrt(ss / 2);
b  = ones(4*ss, 1);

for i = 0:l-1
    for j = 0:l-1
        % Each coarse cell (i,j) spawns 4 fine triangles (2 upper, 2 lower)
        b(i*8*l + 4*j + 1)       = a(i*2*l + 2*j + 1);
        b(i*8*l + 4*j + 2)       = a(i*2*l + 2*j + 1);
        b(i*8*l + 4*j + 3)       = a(i*2*l + 2*j + 1);
        b(i*8*l + 4*j + 4*l + 1) = a(i*2*l + 2*j + 1);
        b(i*8*l + 4*j + 4)       = a(i*2*l + 2*j + 2);
        b(i*8*l + 4*j + 4*l + 2) = a(i*2*l + 2*j + 2);
        b(i*8*l + 4*j + 4*l + 3) = a(i*2*l + 2*j + 2);
        b(i*8*l + 4*j + 4*l + 4) = a(i*2*l + 2*j + 2);
    end
end

end
