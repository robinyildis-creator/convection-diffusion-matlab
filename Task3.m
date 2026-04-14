%% UPPGIFT 3 – Diffusion: Fourierserier vs finita differenser
% PDE: u_tau = u_xx  <=>  u_tau - u_xx = 0
% 0 < x < pi, tau > 0
% Rand: u(0,tau) = 0, u(pi,tau) = 0
% Start: u(x,0) = g(x)
%
% Vi jämför:
%  1) Fourierlösning (referenslösning)
%  2) Finita differenser (explicit schema, stabilitet lambda <= 1/2)
%
% För två olika startdata:
%  g1(x) = x (pi - x)
%  g2(x) = x, x in [0,pi/2), 0 i [pi/2,pi]

clear; clc; close all;

L = pi;
tau_plot = 0.1;
N_modes = 200;

% Definierar g1 & g2
g1 = @(x) x.*(L - x);
g2 = @(x) ( x.* (x <= L/2) );

%% Steg 1: Fourierkoefficienter för referens för g1 & g2
fprintf('Beräknar Fourierkoefficienter...\n');
b1 = fourier_coeffs_g1(N_modes);
b2 = fourier_coeffs_g2(N_modes);

%% Steg 2: Finita differenser för olika nät + jämförelse med Fourier

Nx_list = [20 40 80 160]; % Antalet inre punkter
lambda_target = 0.4; % Håll lambda stabilt

err_g1 = zeros(size(Nx_list));
err_g2 = zeros(size(Nx_list));
dx_list = zeros(size(Nx_list));

for k = 1:length(Nx_list)
    Nx = Nx_list(k);
    dx = L /(Nx+1);
    dx_list(k) = dx;

    % g1
    [x_fd, u_fd_g1] = heat_fd_explicit(g1, tau_plot, Nx, lambda_target, L);
    % Referenslösning via Fourier, på samma x-punkter
    u_ref_g1 = heat_fourier_from_coeffs(x_fd, tau_plot, b1);
    err_g1(k) = max(abs(u_fd_g1 - u_ref_g1));

    % g2
    [x_fd, u_fd_g2] = heat_fd_explicit(g2, tau_plot, Nx, lambda_target, L);
    u_ref_g2 = heat_fourier_from_coeffs(x_fd, tau_plot, b2);
    err_g2(k) = max(abs(u_fd_g2 - u_ref_g2));

    fprintf('Nx = %3d: dx = %.4f, err_g1 = %.3e, err_g2 = %.3e\n', ...
        Nx, dx, err_g1(k), err_g2(k));
end

%% Steg 3: Plottar lösningar vid största Nx

Nx_plot = Nx_list(end);
[x_fd_plot, u_fd_g1_plot] = heat_fd_explicit(g1, tau_plot, Nx_plot, lambda_target, L);
u_ref_g1_plot = heat_fourier_from_coeffs(x_fd_plot, tau_plot, b1);

[x_fd_plot, u_fd_g2_plot] = heat_fd_explicit(g2, tau_plot, Nx_plot, lambda_target, L);
u_ref_g2_plot = heat_fourier_from_coeffs(x_fd_plot, tau_plot, b2);

figure;
subplot(1,2,1);
plot(x_fd_plot, u_ref_g1_plot, 'k-', 'LineWidth', 1.5); hold on;
plot(x_fd_plot, u_fd_g1_plot, 'ro', 'MarkerSize', 4);
title(sprintf('g_1(x)=x(\\pi-x), \\tau=%.2f', tau_plot));
legend('Fourier (ref)','FD explicit','Location','Best');
xlabel('x'); ylabel('u(x,\tau)');

subplot(1,2,2);
plot(x_fd_plot, u_ref_g2_plot, 'k-', 'LineWidth', 1.5); hold on;
plot(x_fd_plot, u_fd_g2_plot, 'ro', 'MarkerSize', 4);
title(sprintf('g_2(x), \\tau=%.2f', tau_plot));
legend('Fourier (ref)','FD explicit','Location','Best');
xlabel('x'); ylabel('u(x,\tau)');

sgtitle('Jämförelse Fourier vs finita differenser (största Nx)');

%% Steg 4: Fel som funktion av nätstorleken

figure;
loglog(dx_list, err_g1, 'o-', 'LineWidth', 1.5); hold on;
loglog(dx_list, err_g2, 's-', 'LineWidth', 1.5);
grid on;
xlabel('dx');
ylabel('max|u_{FD} - u_{Fourier}|');
title(sprintf('Fel vid \\tau = %.2f', tau_plot));
legend('g_1(x)=x(\pi-x)', 'g_2(x)', 'Location','Best');

%% ===== LOKALA FUNKTIONER NEDAN =====

function b = fourier_coeffs_g1(N_modes)
    % Fourierkoefficienter för g1(x) = x(pi - x) på [0,pi]
    n = (1:N_modes).';
    b = 4*(1 - (-1).^n) ./ (pi * n.^3);
end

function b = fourier_coeffs_g2(N_modes)
    % Fourierkoefficienter för g2(x) = x på [0,pi/2], 0 på (pi/2,pi]
    n = (1:N_modes).';
    b = -cos(pi*n/2)./n + 2*sin(pi*n/2) ./ (pi*n.^2);
end



function u = heat_fourier_from_coeffs(x, tau, b)
% HEAT_FOURIER_FROM_COEFFS
% Returnerar Fourierlösningen
%   u(x,tau) = sum_{n=1}^N b_n e^{-n^2 tau} sin(nx)
% på vektorn x, given vektor b med fourierkoefficienter.

    x = x(:).';                    % radvektor
    N_modes = numel(b);
    u = zeros(size(x));
    for n = 1:N_modes
        u = u + b(n)*exp(-n^2 * tau).*sin(n*x);
    end
    u = u.';                       % tillbaka till kolumnvektor
end


function [x, u] = heat_fd_explicit(g_handle, tau_final, Nx, lambda_target, L)
% HEAT_FD_EXPLICIT
% Explicit finita-differenslösning till u_tau = u_xx på (0,L)
% med u(0,t)=u(L,t)=0 och u(x,0)=g(x).
%
% Nx = antal inre punkter.
% lambda_target = önskat lambda = dt/dx^2 (<=1/2 för stabilitet).
% L = domänlängd (här pi).

    dx = L/(Nx+1);
    x = (1:Nx)'*dx;               % inre punkter
    % Välj dt så att lambda <= lambda_target och vi landar på tau_final.
    dt0 = lambda_target * dx^2;
    N_steps = ceil(tau_final / dt0);
    dt = tau_final / N_steps;
    lambda = dt/dx^2;

    if lambda > 0.5
        warning('Instabilt schema: lambda = %.3f > 0.5', lambda);
    end

    % Initialvillkor
    u = g_handle(x);
    t = 0;

    % Tidsstegring
    for n = 1:N_steps
        u_new = u;

        % Inre punkter 2..Nx-1
        for j = 2:Nx-1
            u_new(j) = u(j) + lambda*(u(j-1) - 2*u(j) + u(j+1));
        end

        % Randpunkter (med u(0)=0 och u(Nx+1)=0)
        u_new(1)   = u(1)   + lambda*(0       - 2*u(1)   + u(2));
        u_new(Nx)  = u(Nx)  + lambda*(u(Nx-1) - 2*u(Nx)  + 0);

        u = u_new;
        t = t + dt;
    end

    % t ~ tau_final (pga dt = tau_final/N_steps)
end