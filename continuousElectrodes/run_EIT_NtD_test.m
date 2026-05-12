% run_EIT_NtD_test.m
% Top-level test script for EIT reconstruction using the NtD map.
%
% Differences from the CEM version (run_EIT_test.m):
%   - No electrodes or contact impedances
%   - Boundary data = continuous nodal potentials on all boundary nodes
%   - Neumann patterns are sinusoidal functions of boundary angle
%   - Forward solver is CG_NtD (purely nodal, NN x NN system)
%
% REQUIRED .mat FILES (same as CEM version):
%   WGmesh16e48.mat  (NT=512)   <-- starting mesh
%   WGmesh16e58.mat  (NT=2048)
%
% REQUIRED TOOLBOX: UNLocBoX (prox_tv, norm_tv)
%   addpath(genpath('path/to/unlocbox'))
%
% SHARED FILES (copy from EIT_CG folder):
%   trans1.m, itrans1.m, convert_mesh.m
%   g1.m, prox_tv1.m, norm_tv1.m, surftri_forWG.m

clear; clc;

%% --- Parameters --------------------------------------------------------
lambda = 0.0001;   % TV regularisation weight
t_iter = 20;       % FISTA iterations per level

%% --- Define true conductivity on NT=512 mesh ---------------------------
D  = load('WGmesh16e48.mat');
NT = D.NT;
n1 = D.elem(:,1); n2 = D.elem(:,2); n3 = D.elem(:,3);
wx = (D.node(n1,1) + D.node(n2,1) + D.node(n3,1)) / 3;
wy = (D.node(n1,2) + D.node(n2,2) + D.node(n3,2)) / 3;

z_true = ones(NT, 1);
z_true(wx>0.15 & wx<0.35 & wy>0.70 & wy<0.90) = 1.3;
z_true(wx>0.70 & wx<0.90 & wy>0.65 & wy<0.85) = 1.3;
z_true(wx>0.65 & wx<0.85 & wy>0.15 & wy<0.35) = 1.3;
z_true(wx>0.10 & wx<0.30 & wy>0.15 & wy<0.35) = 1.3;

%% --- Level 1: NT = 512 -------------------------------------------------
fprintf('=== Level 1: NT=512 ===\n');
x0 = ones(NT, 1);
[xx1, ~, ~] = FISTAtenAD1N_NtD(x0,  z_true, t_iter, lambda);
[xx1, ~, ~] = FISTAtenAD1N_NtD(xx1, z_true, t_iter, lambda);
[xx1, ~, ~] = FISTAtenAD1N_NtD(xx1, z_true, t_iter, lambda);

%% --- Level 2: NT = 2048 ------------------------------------------------
fprintf('=== Level 2: NT=2048 ===\n');
D2 = load('WGmesh16e58.mat'); NT2 = D2.NT;
n1=D2.elem(:,1); n2=D2.elem(:,2); n3=D2.elem(:,3);
wx2=(D2.node(n1,1)+D2.node(n2,1)+D2.node(n3,1))/3;
wy2=(D2.node(n1,2)+D2.node(n2,2)+D2.node(n3,2))/3;
z_true2 = ones(NT2,1);
z_true2(wx2>0.15&wx2<0.35&wy2>0.70&wy2<0.90)=1.3;
z_true2(wx2>0.70&wx2<0.90&wy2>0.65&wy2<0.85)=1.3;
z_true2(wx2>0.65&wx2<0.85&wy2>0.15&wy2<0.35)=1.3;
z_true2(wx2>0.10&wx2<0.30&wy2>0.15&wy2<0.35)=1.3;

x0_2 = convert_mesh(xx1);
[xx2, ~, ~] = FISTAtenAD1N_NtD(x0_2, z_true2, t_iter, lambda);
[xx2, ~, ~] = FISTAtenAD1N_NtD(xx2,  z_true2, t_iter, lambda);
[xx2, ~, ~] = FISTAtenAD1N_NtD(xx2,  z_true2, t_iter, lambda);

%% --- Visualise result --------------------------------------------------
fprintf('=== Visualising Level 2 result ===\n');
qq   = xx2;
node = D2.node;
elem = D2.elem;
surftri_forWG

%% --- Save --------------------------------------------------------------
save('EIT_NtD_result.mat', 'xx1', 'xx2', 'z_true', 'z_true2', 'lambda');
fprintf('Results saved to EIT_NtD_result.mat\n');
