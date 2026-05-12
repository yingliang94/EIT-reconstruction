function z = FFten1_NtD(x, para)
% FFTEN1_NtD  Full objective: data fidelity + TV regularisation (NtD version).
%
%   z = FFten1_NtD(x, para)

z = ften_NtD(x) + g1(x, para);

end
