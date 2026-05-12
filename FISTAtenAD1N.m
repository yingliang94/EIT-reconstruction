function [xx, i, j] = FISTAtenAD1N(x0, z, t, para)
% FISTAtenAD1N  FISTA with TV regularisation for EIT conductivity reconstruction.
%
%   [xx, i, j] = FISTAtenAD1N(x0, z, t, para)
%
%   Minimises:  F(sigma) = f(sigma) + g(sigma)
%     f = sum over 10 current patterns of ||U_k(sigma) - U_k^obs||^2
%     g = para * TV(sigma)   (anisotropic total variation)
%
%   Algorithm: FISTA (Beck & Teboulle 2009) with backtracking line search.
%
%   Inputs:
%     x0   - initial conductivity estimate (NT x 1)
%     z    - true conductivity for generating synthetic data (NT x 1)
%     t    - maximum number of outer iterations
%     para - regularisation weight lambda
%
%   Outputs:
%     xx   - reconstructed conductivity (NT x 1)
%     i    - number of outer iterations taken
%     j    - final backtracking steps used in last iteration
%
%   Requires: big_U_find, CGM, pten1N, FFten1, Qten1N, ften, gradftenN,
%             fone, gradfone, g1, trans1, itrans1, prox_tv1, norm_tv1

global Current1 Current2 Current3 Current4 Current5 ...
       Current6 Current7 Current8 Current9 Current10 ...
       big_u1 big_u2 big_u3 big_u4 big_u5 ...
       big_u6 big_u7 big_u8 big_u9 big_u10

% --- Define 10 trigonometric current patterns (16 electrodes) -----------
for k = 1:16
    Current1(k)  = sin(    (k-1)*pi/8);
    Current2(k)  = sin(2 * (k-1)*pi/8);
    Current3(k)  = sin(3 * (k-1)*pi/8);
    Current4(k)  = sin(4 * (k-1)*pi/8);
    Current5(k)  = sin(5 * (k-1)*pi/8);
    Current6(k)  = sin(6 * (k-1)*pi/8);
    Current7(k)  = sin(7 * (k-1)*pi/8);
    Current8(k)  = sin(    (k-1)*pi/8  + 3*pi/16);
    Current9(k)  = sin(2 * (k-1)*pi/8  + 3*pi/16);
    Current10(k) = sin(3 * (k-1)*pi/8  + 3*pi/16);
end
Current1  = Current1(:);   Current2  = Current2(:);   Current3  = Current3(:);
Current4  = Current4(:);   Current5  = Current5(:);   Current6  = Current6(:);
Current7  = Current7(:);   Current8  = Current8(:);   Current9  = Current9(:);
Current10 = Current10(:);

% Fixed noise seeds (reproducible 0.1% noise)
rand1  = [0.8147;0.9058;0.1270;0.9134;0.6324;0.0975;0.2785;0.5469;0.9575;0.9649;0.1576;0.9706;0.9572;0.4854;0.8003;0.1419];
rand2  = [0.4218;0.9157;0.7922;0.9595;0.6557;0.0357;0.8491;0.9340;0.6787;0.7577;0.7431;0.3922;0.6555;0.1712;0.7060;0.0318];
rand3  = [0.2769;0.0462;0.0971;0.8235;0.6948;0.3171;0.9502;0.0344;0.4387;0.3816;0.7655;0.7952;0.1869;0.4898;0.4456;0.6463];
rand4  = [0.7094;0.7547;0.2760;0.6797;0.6551;0.1626;0.1190;0.4984;0.9597;0.3404;0.5853;0.2238;0.7513;0.2551;0.5060;0.6991];
rand5  = [0.8909;0.9593;0.5472;0.1386;0.1493;0.2575;0.8407;0.2543;0.8143;0.2435;0.9293;0.3500;0.1966;0.2511;0.6160;0.4733];
rand6  = [0.3517;0.8308;0.5853;0.5497;0.9172;0.2858;0.7572;0.7537;0.3804;0.5678;0.0759;0.0540;0.5308;0.7792;0.9340;0.1299];
rand7  = [0.5688;0.4694;0.0119;0.3371;0.1622;0.7943;0.3112;0.5285;0.1656;0.6020;0.2630;0.6541;0.6892;0.7482;0.4505;0.0838];
rand8  = [0.2290;0.9133;0.1524;0.8258;0.5383;0.9961;0.0782;0.4427;0.1067;0.9619;0.0046;0.7749;0.8173;0.8687;0.0844;0.3998];
rand9  = [0.2599;0.8001;0.4314;0.9106;0.1818;0.2638;0.1455;0.1361;0.8693;0.5797;0.5499;0.1450;0.8530;0.6221;0.3510;0.5132];
rand10 = [0.4018;0.0760;0.2399;0.1233;0.1839;0.2400;0.4173;0.0497;0.9027;0.9448;0.4909;0.4893;0.3377;0.9001;0.3692;0.1112];

% --- Generate synthetic observations (forward solve on true conductivity z)
% Add 0.1% noise with fixed seeds for reproducibility
big_u1  = big_U_find(z, Current1);   big_u1  = big_u1  + 0.001*abs(max(big_u1)) *rand1;
big_u2  = big_U_find(z, Current2);   big_u2  = big_u2  + 0.001*abs(max(big_u2)) *rand2;
big_u3  = big_U_find(z, Current3);   big_u3  = big_u3  + 0.001*abs(max(big_u3)) *rand3;
big_u4  = big_U_find(z, Current4);   big_u4  = big_u4  + 0.001*abs(max(big_u4)) *rand4;
big_u5  = big_U_find(z, Current5);   big_u5  = big_u5  + 0.001*abs(max(big_u5)) *rand5;
big_u6  = big_U_find(z, Current6);   big_u6  = big_u6  + 0.001*abs(max(big_u6)) *rand6;
big_u7  = big_U_find(z, Current7);   big_u7  = big_u7  + 0.001*abs(max(big_u7)) *rand7;
big_u8  = big_U_find(z, Current8);   big_u8  = big_u8  + 0.001*abs(max(big_u8)) *rand8;
big_u9  = big_U_find(z, Current9);   big_u9  = big_u9  + 0.001*abs(max(big_u9)) *rand9;
big_u10 = big_U_find(z, Current10);  big_u10 = big_u10 + 0.001*abs(max(big_u10))*rand10;

% --- Load mesh to get NT ------------------------------------------------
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
    error('FISTAtenAD1N: no mesh defined for NT = %d.', ll);
end
NT = D.NT;

% --- Precompute sensitivity matrices dA/d(sigma_i) and save to disk ----
% sparse_i = CGM(e_i)  where e_i is the i-th basis vector
Matname = ['test_' num2str(para) '.mat'];
save(Matname, 'big_u1','big_u2','big_u3','big_u4','big_u5', ...
              'big_u6','big_u7','big_u8','big_u9','big_u10', ...
              'Current1','Current2','Current3','Current4','Current5', ...
              'Current6','Current7','Current8','Current9','Current10');

fprintf('Precomputing %d sensitivity matrices...\n', NT);
for ii = 1:NT
    h = zeros(NT, 1);
    h(ii) = 1;
    GG = CGM(h);
    varname = ['sparse_' num2str(ii)];
    eval([varname ' = GG;']);
    save(Matname, varname, '-append');
end
fprintf('Done.\n');

% --- FISTA main loop ----------------------------------------------------
L_init = 0.01;
eta    = 2;
maxLS  = 100;       % max backtracking steps

x_cur = x0;
y_cur = x0;
tt    = 1;

xx = x0;
for i = 1:t

    % Backtracking line search for Lipschitz constant
    L_try = L_init;
    for j = 0:maxLS
        qq = pten1N(L_try * eta^j, y_cur, para);
        if FFten1(qq, para) - Qten1N(L_try*eta^j, qq, y_cur, para) > 0
            L_try = L_try * eta^j;
        else
            L_init = L_try * eta^j;
            break;
        end
    end

    % Update iterates
    x_new = qq;
    tt_new = (1 + sqrt(1 + 4*tt^2)) / 2;
    y_new  = x_new + (tt - 1)/tt_new * (x_new - x_cur);

    fprintf('Iter %d | F = %.6e\n', i, ften(y_new));

    % Convergence check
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
