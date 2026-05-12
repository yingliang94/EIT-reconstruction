function m = ften_NtD(x)
% FTEN_NtD  Total data fidelity over all 10 Neumann patterns.
%
%   m = ften_NtD(x)
%
%   Input:
%     x  - conductivity vector (NT x 1)
%
%   Output:
%     m  - sum_{k=1}^{10} ||u_bnd_k(x) - big_u_k||^2

global G1 G2 G3 G4 G5 G6 G7 G8 G9 G10 ...
       big_u1 big_u2 big_u3 big_u4 big_u5 ...
       big_u6 big_u7 big_u8 big_u9 big_u10

m = fone_NtD(x, G1,  big_u1)  + fone_NtD(x, G2,  big_u2)  + ...
    fone_NtD(x, G3,  big_u3)  + fone_NtD(x, G4,  big_u4)  + ...
    fone_NtD(x, G5,  big_u5)  + fone_NtD(x, G6,  big_u6)  + ...
    fone_NtD(x, G7,  big_u7)  + fone_NtD(x, G8,  big_u8)  + ...
    fone_NtD(x, G9,  big_u9)  + fone_NtD(x, G10, big_u10);

end
