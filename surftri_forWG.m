% surftri_forWG.m
% Visualise element-wise solution qq on the triangular mesh.
%
% Expects in workspace: node, elem, qq
% (node and elem are loaded from the mesh .mat; qq is the solution vector)

p = node';
t = elem';

x = p(1,:);
y = p(2,:);
P = [x(t(:)); y(t(:))];
T = reshape(1:size(P,2), [3, size(P,2)/3]);

figure;
tmp = [qq'; qq'; qq'];
trisurf(T', P(1,:), P(2,:), tmp(:));
shading flat;
colorbar;
xlabel('x'); ylabel('y'); zlabel('\sigma');
title('Reconstructed conductivity');
