function z = FFten1(x, para)
% FFTEN1  Full objective: data fidelity + TV regularisation.
%
%   z = FFten1(x, para)
%
%   z = ften(x) + g1(x, para)
%
%   Inputs:
%     x    - conductivity vector (NT x 1)
%     para - regularisation weight lambda

z = ften(x) + g1(x, para);

end
