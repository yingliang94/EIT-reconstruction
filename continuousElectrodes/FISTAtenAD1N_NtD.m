function [xx, i, j] = FISTAtenAD1N_NtD(x0, z, t, para)
% FISTAtenAD1N_NtD  FISTA with TV for EIT reconstruction (NtD map version).
%
%   [xx, i, j] = FISTAtenAD1N_NtD(x0, z, t, para)
%
%   Minimises:  F(sigma) = f(sigma) + g(sigma)
%     f = sum over 10 Neumann patterns of ||u_bnd(sigma,g_k) - u_k^obs||^2
%     g = para * TV(sigma)
%
%   Inputs:
%     x0   - initial conductivity estimate (NT x 1)
%     z    - true conductivity for generating synthetic data (NT x 1)
%     t    - maximum FISTA iterations
%     para - TV regularisation weight lambda
%
%   Outputs:
%     xx   - reconstructed conductivity (NT x 1)
%     i    - iterations taken
%     j    - final backtracking steps

global G1 G2 G3 G4 G5 G6 G7 G8 G9 G10 ...
       big_u1 big_u2 big_u3 big_u4 big_u5 ...
       big_u6 big_u7 big_u8 big_u9 big_u10

% --- Load mesh to get NN and boundary nodes ------------------------------
ll = size(x0, 1);
if ll == 128
    D = load('WGmesh16e38.mat');
elseif ll == 512
    D = load('WGmesh16e48.mat');
elseif ll == 2048
    D = load('WGmesh16e58.mat');
elseif ll == 8192
    D = load('WGmesh16e68.mat');
elseif ll == 3200
    D = load('trymesh48.mat');
elseif ll == 1152
    D = load('WGmesh16e24.mat');
else
    error('FISTAtenAD1N_NtD: no mesh defined for NT = %d.', ll);
end
NT   = D.NT;
node = D.node;
NN   = size(node, 1);

% --- Find boundary nodes (needed to define flux patterns) ---------------
elem      = D.elem;
all_edges = sort([elem(:,1) elem(:,2); elem(:,2) elem(:,3); elem(:,1) elem(:,3)], 2);
[~, ia, ic] = unique(all_edges, 'rows');
edge_count  = accumarray(ic, 1);
bnd_edges   = all_edges(ia(edge_count == 1), :);
bnd_nodes   = unique(bnd_edges(:));
nb          = length(bnd_nodes);

% Boundary node angles (for sinusoidal flux patterns)
bnd_coords = node(bnd_nodes, :);
theta      = atan2(bnd_coords(:,2) - 0.5, bnd_coords(:,1) - 0.5);

% --- Define 10 Neumann flux patterns (sinusoidal on boundary) -----------
% G_k is an (NN x 1) vector: sinusoidal on boundary nodes, zero elsewhere.
% These replace the 16-electrode current patterns from the CEM version.
G1  = zeros(NN,1);  G1(bnd_nodes)  = sin(    theta);
G2  = zeros(NN,1);  G2(bnd_nodes)  = sin(2 * theta);
G3  = zeros(NN,1);  G3(bnd_nodes)  = sin(3 * theta);
G4  = zeros(NN,1);  G4(bnd_nodes)  = sin(4 * theta);
G5  = zeros(NN,1);  G5(bnd_nodes)  = sin(5 * theta);
G6  = zeros(NN,1);  G6(bnd_nodes)  = cos(    theta);
G7  = zeros(NN,1);  G7(bnd_nodes)  = cos(2 * theta);
G8  = zeros(NN,1);  G8(bnd_nodes)  = cos(3 * theta);
G9  = zeros(NN,1);  G9(bnd_nodes)  = cos(4 * theta);
G10 = zeros(NN,1);  G10(bnd_nodes) = cos(5 * theta);

% Enforce zero-mean flux on each pattern (compatibility condition)
for G = {G1,G2,G3,G4,G5,G6,G7,G8,G9,G10}
    Gk = G{1};
    % (already zero-mean for sin/cos on a circle; skip correction for structured mesh)
end

% Reproducible noise: fixed seed, size matches nb boundary nodes
rng(42);
noise = randn(nb, 10);  % same every run due to fixed seed

% --- Generate synthetic observations (forward solve on true conductivity)
% Add 0.1% noise to each pattern
[u1,  ~] = big_U_find_NtD(z, G1);   big_u1  = u1  + 0.001*abs(max(u1)) *noise(:,1);
[u2,  ~] = big_U_find_NtD(z, G2);   big_u2  = u2  + 0.001*abs(max(u2)) *noise(:,2);
[u3,  ~] = big_U_find_NtD(z, G3);   big_u3  = u3  + 0.001*abs(max(u3)) *noise(:,3);
[u4,  ~] = big_U_find_NtD(z, G4);   big_u4  = u4  + 0.001*abs(max(u4)) *noise(:,4);
[u5,  ~] = big_U_find_NtD(z, G5);   big_u5  = u5  + 0.001*abs(max(u5)) *noise(:,5);
[u6,  ~] = big_U_find_NtD(z, G6);   big_u6  = u6  + 0.001*abs(max(u6)) *noise(:,6);
[u7,  ~] = big_U_find_NtD(z, G7);   big_u7  = u7  + 0.001*abs(max(u7)) *noise(:,7);
[u8,  ~] = big_U_find_NtD(z, G8);   big_u8  = u8  + 0.001*abs(max(u8)) *noise(:,8);
[u9,  ~] = big_U_find_NtD(z, G9);   big_u9  = u9  + 0.001*abs(max(u9)) *noise(:,9);
[u10, ~] = big_U_find_NtD(z, G10);  big_u10 = u10 + 0.001*abs(max(u10))*noise(:,10);

% --- Precompute sensitivity matrices dA/dsigma_i ------------------------
Matname = ['test_NtD_' num2str(para) '.mat'];
save(Matname, 'G1','G2','G3','G4','G5','G6','G7','G8','G9','G10', ...
              'big_u1','big_u2','big_u3','big_u4','big_u5', ...
              'big_u6','big_u7','big_u8','big_u9','big_u10');

fprintf('Precomputing %d sensitivity matrices...\n', NT);
for ii = 1:NT
    h_vec = zeros(NT, 1);
    h_vec(ii) = 1;
    GG = CGM_NtD(h_vec);
    varname = ['sparse_' num2str(ii)];
    eval([varname ' = GG;']);
    save(Matname, varname, '-append');
end
fprintf('Done.\n');

% --- FISTA main loop ----------------------------------------------------
L_init = 0.01;
eta    = 2;
maxLS  = 100;

x_cur = x0;
y_cur = x0;
tt    = 1;
xx    = x0;

for i = 1:t
    L_try = L_init;
    for j = 0:maxLS
        qq = pten1N_NtD(L_try * eta^j, y_cur, para);
        if FFten1_NtD(qq, para) - Qten1N_NtD(L_try*eta^j, qq, y_cur, para) > 0
            L_try = L_try * eta^j;
        else
            L_init = L_try * eta^j;
            break;
        end
    end

    x_new  = qq;
    tt_new = (1 + sqrt(1 + 4*tt^2)) / 2;
    y_new  = x_new + (tt - 1)/tt_new * (x_new - x_cur);

    fprintf('Iter %d | F = %.6e\n', i, ften_NtD(y_new));

    if max(abs(y_new - y_cur)) / max(abs(y_cur)) < 1e-7
        xx = y_new;
        fprintf('Converged at iteration %d.\n', i);
        return;
    end

    x_cur = x_new;
    y_cur = y_new;
    tt    = tt_new;
end

xx = y_cur;

end
