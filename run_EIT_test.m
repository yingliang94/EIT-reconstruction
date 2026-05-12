% run_EIT_test.m
% Top-level test script for EIT reconstruction using CG-P1 forward solver.
%
% PIPELINE:
%   1. Define a piecewise-constant true conductivity on the coarsest mesh (NT=512)
%   2. Run FISTA reconstruction at that resolution
%   3. Prolongate to finer mesh and refine (multi-resolution continuation)
%   4. Visualise the result
%
% REQUIRED .mat FILES (must be on MATLAB path):
%   WGmesh16e38.mat   (NT =   128 elements, coarsest)
%   WGmesh16e48.mat   (NT =   512 elements)  <-- starting mesh here
%   WGmesh16e58.mat   (NT =  2048 elements)
%   WGmesh16e68.mat   (NT =  8192 elements)
%   WGmesh16e78.mat   (NT = 32768 elements, finest)
%
% Each .mat must contain: node, elem, edge, ele2edge, LE, NT, NE, l, NL
%
% REQUIRED TOOLBOX:
%   UNLocBoX (for prox_tv1 and norm_tv1):
%   https://epfl-lts2.github.io/unlocbox-html/
%   Install and call:  addpath(genpath('path/to/unlocbox'))

clear; clc;

%% --- Parameters --------------------------------------------------------
lambda = 0.0001;    % TV regularisation weight
t_iter = 20;        % FISTA iterations per level

%% --- Define true conductivity on NT=512 mesh ---------------------------
D  = load('WGmesh16e48.mat');
NT = D.NT;                      % should be 512
w  = zeros(NT, 2);              % element centroids
n1 = D.elem(:,1); n2 = D.elem(:,2); n3 = D.elem(:,3);
w(:,1) = (D.node(n1,1) + D.node(n2,1) + D.node(n3,1)) / 3;
w(:,2) = (D.node(n1,2) + D.node(n2,2) + D.node(n3,2)) / 3;

% Background conductivity = 1, four inclusions = 1.3
z_true = ones(NT, 1);
z_true(w(:,1)>0.15 & w(:,1)<0.35 & w(:,2)>0.70 & w(:,2)<0.90) = 1.3;
z_true(w(:,1)>0.70 & w(:,1)<0.90 & w(:,2)>0.65 & w(:,2)<0.85) = 1.3;
z_true(w(:,1)>0.65 & w(:,1)<0.85 & w(:,2)>0.15 & w(:,2)<0.35) = 1.3;
z_true(w(:,1)>0.10 & w(:,1)<0.30 & w(:,2)>0.15 & w(:,2)<0.35) = 1.3;

%% --- Level 1: NT = 512 -------------------------------------------------
fprintf('=== Level 1: NT=512 ===\n');
x0 = ones(NT, 1);                              % uniform initial guess
[xx1, ~, ~] = FISTAtenAD1N(x0,    z_true, t_iter, lambda);
[xx1, ~, ~] = FISTAtenAD1N(xx1,   z_true, t_iter, lambda);
[xx1, ~, ~] = FISTAtenAD1N(xx1,   z_true, t_iter, lambda);

%% --- Level 2: NT = 2048 ------------------------------------------------
fprintf('=== Level 2: NT=2048 ===\n');
x0_2 = convert_mesh(xx1);                     % prolongate to finer mesh
% z_true for level 2 (recompute on finer mesh)
D2 = load('WGmesh16e58.mat'); NT2 = D2.NT;
w2 = zeros(NT2,2);
n1=D2.elem(:,1); n2=D2.elem(:,2); n3=D2.elem(:,3);
w2(:,1)=(D2.node(n1,1)+D2.node(n2,1)+D2.node(n3,1))/3;
w2(:,2)=(D2.node(n1,2)+D2.node(n2,2)+D2.node(n3,2))/3;
z_true2 = ones(NT2,1);
z_true2(w2(:,1)>0.15&w2(:,1)<0.35&w2(:,2)>0.70&w2(:,2)<0.90)=1.3;
z_true2(w2(:,1)>0.70&w2(:,1)<0.90&w2(:,2)>0.65&w2(:,2)<0.85)=1.3;
z_true2(w2(:,1)>0.65&w2(:,1)<0.85&w2(:,2)>0.15&w2(:,2)<0.35)=1.3;
z_true2(w2(:,1)>0.10&w2(:,1)<0.30&w2(:,2)>0.15&w2(:,2)<0.35)=1.3;

[xx2, ~, ~] = FISTAtenAD1N(x0_2,  z_true2, t_iter, lambda);
[xx2, ~, ~] = FISTAtenAD1N(xx2,   z_true2, t_iter, lambda);
[xx2, ~, ~] = FISTAtenAD1N(xx2,   z_true2, t_iter, lambda);

%% --- Visualise result --------------------------------------------------
fprintf('=== Visualising Level 2 result ===\n');
qq   = xx2;
node = D2.node;
elem = D2.elem;
surftri_forWG

%% --- Save results ------------------------------------------------------
save('EIT_test_result.mat', 'xx1', 'xx2', 'z_true', 'z_true2', 'lambda');
fprintf('Results saved to EIT_test_result.mat\n');
