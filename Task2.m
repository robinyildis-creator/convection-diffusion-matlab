clear; clc; close all;
rng(1);    % För att kunna reproducera

%% Steg 1: Generera data i M slumpmässiga punkter
M = 1000; % Antal mätpunkter
Omega = [0 1; 0 1]; % [x-min, x-max; y-min, y-max]

xp = rand(M,1); % x-koordinater
yp = rand(M,1); % y-koordinater

% Det sanna vindfältet
v1_true = yp;
v2_true = 1 - xp;

% Sanna rökproduktionen f(x,y) enligt en enhetspuff i en cirkel
r = sqrt((xp - 0.5).^2 + (yp - 0.5).^2);
f_true = double(r < 0.1); % 1 om inne i cirkeln, annars 0

%% Steg 2: Fourierinterpolering av v1, v2, f
% Bas: exp(i*kappa*(n1*x + n2*y)) för |n1|,|n2| ≤ N
N_four = 6;
kappa = 2*pi;

n = -N_four:N_four;
[n1_grid, n2_grid] = ndgrid(n,n);
n1_vec = n1_grid(:); % Vektor med alla n1
n2_vec = n2_grid(:); % Vektor med alla n2
K = numel(n1_vec);   % Antalet basfunktioner

% Bygger designmatrisen
% Phi(p,k) = exp(i*kappa*(n1_vec(k)*xp(p) + n2_vec(k)*yp(p)))
Phi = exp(1i * kappa * (xp * n1_vec.' + yp * n2_vec.'));

% Minsta-kvadrat-lösningar
v1_hat = Phi \ v1_true; % Koefficienter till v1
v2_hat = Phi \ v2_true; % Koefficienter till v2
f_hat = Phi \ f_true;  % Koefficienter till f

%% Kontroll av interpolering på finare fält
x_test = linspace(0,1,60);
y_test = linspace(0,1,60);
[XT,YT] = meshgrid(x_test,y_test);
[v1_t, v2_t, f_t] = approx_fields(XT, YT, ...
    v1_hat, v2_hat, f_hat, n1_vec, n2_vec, kappa);

figure;
subplot(1,2,1);
surf(XT,YT,reshape(f_t,size(XT))); title('f̃(x,y) – Fourier');
subplot(1,2,2);
scatter(xp,yp,8,f_true,'filled'); title('Data f(x_p)');
colorbar;

%% Steg 3: Lös konvektionsproblemet numeriskt med karakteristikor
% ṽ(x)·∇u = f̃(x) i Ω = [0,1]x[0,1]
% Randvillkor: u(x1,0)=0, u(0,x2)=0 (inflödesrand)
% Vi använder karakteristikor BAKÅT:
%  dX/ds = - ṽ(X(s)),    X(0) = x0
%  du/ds =  f̃(X(s)),
%  u(x0) = ∫_0^T f̃(X(s)) ds, där T är tiden det tar att nå inflödesranden.

K_grid = 200; % Antal punkter i varje riktning
x_vals = (1:K_grid)/K_grid;
y_vals = (1:K_grid)/K_grid;

[XX,YY] = meshgrid(x_vals, y_vals);
U = zeros(size(XX));

dt_char = 0.01; % Tidssteg längs karakteristikan
max_steps = 4000; % Max antal steg

for j = 1:K_grid
    for i = 1:K_grid
        % Startpunkt x0 = (x,y)
        x = XX(j,i);
        y = YY(j,i);

        I = 0;  % Integral längs banan
        for nstep = 1:max_steps
            if x <= 0 || y <= 0
                break;
            end

            [v1_loc, v2_loc, f_loc] = approx_fields(x, y, ...
                v1_hat, v2_hat, f_hat, n1_vec, n2_vec, kappa);
            
            v1_loc = v1_loc(1);
            v2_loc = v2_loc(1);
            f_loc  = f_loc(1);
            
            % Eulers metod bakåt i "tid" (s)
            I = I + f_loc*dt_char;           % integrera f̃
            x = x - v1_loc*dt_char;         % dX/ds = -ṽ
            y = y - v2_loc*dt_char;
        end

        U(j,i) = I;
    end
    fprintf('Rad %d av %dklar.\n', j, K_grid);
end

%% Steg 4: Plotta resultatet (contour och mesh)
figure;
subplot(1,2,1);
contourf(XX,YY,U,20); colorbar;
title('u(x,y) – contour (Fourier + karakteristikor)');
xlabel('x'); ylabel('y'); axis equal tight;

subplot(1,2,2);
mesh(XX,YY,U);
title('u(x,y) – mesh (Fourier + karakteristikor)');
xlabel('x'); ylabel('y'); zlabel('u(x,y)');
shading interp;

%% LOKAL FUNKTION: approx_fields
% ---------------------------------------------------------------
% [v1_tilde, v2_tilde, f_tilde] = approx_fields(x, y, ...
%    v1_hat, v2_hat, f_hat, n1_vec, n2_vec, kappa)
%
% x,y kan vara skalärer eller matriser; de omformas internt till vektorer.
% Returnerar realdelen av Fourierapproximationerna v1, v2, f.

function [v1_tilde, v2_tilde, f_tilde] = approx_fields(x, y, ...
    v1_hat, v2_hat, f_hat, n1_vec, n2_vec, kappa)

    x = x(:);
    y = y(:);
    Mq = numel(x);

    % Phi_q(m,k) = exp(i*kappa*(n1_vec(k)*x(m) + n2_vec(k)*y(m)))
    Phi_q = exp(1i * kappa * (x * n1_vec.' + y * n2_vec.'));  % Mq x K

    v1_tilde = real(Phi_q * v1_hat);
    v2_tilde = real(Phi_q * v2_hat);
    f_tilde  = real(Phi_q * f_hat);

    % Vill du ha samma shape som indata (om x,y var meshgrid),
    % så kan du forma om utanför funktionen, t.ex.:
    % v1_tilde = reshape(v1_tilde, size(x_original));
end
