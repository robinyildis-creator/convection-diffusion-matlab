%% UPPGIFT 4a – Slumpvandring (Monte Carlo) för konvektion–diffusion
% Kräver hjälpfilerna:
%   Projector.m
%   PolarDensity.m
%   animera_slumpvandring.m
%   animera_slumpvandring_geo.m
%
% Idé:
%  - Vi simulerar många partiklar X_n som rör sig enligt
%        X_{n+1} = X_n + v(X_n)*dt + sqrt(2*c*dt)*N(0,I)
%  - animera_slumpvandring.*-filerna sköter själva animeringen
%    och beräkningen av en Monte Carlo-approximation av lösningen ρ.
%  - Här väljer vi vindfält v, initialtillstånd g och sampling
%    (sample_fun, sample_dist), och studerar hur diffusion c påverkar
%    både den visuella och den kvantitativa spridningen.

clear; clc; close all;

%% Grundparametrar för simuleringarna
% -------------------------------------------------------------

K  = 2000;       % Antal partiklar
N  = 200;        % Antal tidssteg
M  = 40;         % Antal gridpunkter i varje riktning
dt = 0.02;       % Tidssteg

rng(1);          % För att kunna reproducera

%% Definition av sampling, vindfält och initialfördelning
% -------------------------------------------------------------
% Domänen i animera_slumpvandring:
%   x ∈ [0,1], y ∈ [0,2]
% (det syns i hjälpkoden via Projector([0,1],[0,2]) och xMesh/yMesh)

% 1) Startpunkter: uniformt fördelade i [0,1]×[0,2]
sample_fun  = @(K) deal(rand(K,1), 2*rand(K,1));

% 2) Tätheten till denna startfördelning (behövs för importance sampling)
%    Uniform på rektangeln → täthet = 1 / area = 1/2.
sample_dist = @(x,y) (1/2) * ones(size(x));

% 3) Vindfält v(x,y).
%    Vi tar ett "roterande" fält runt ungefär (0.5,1):
%       v1(x,y) = -(y-1),   v2(x,y) = x-0.5
v = @(x,y) deal(-(y-1), (x-0.5));

% 4) Initial rökfördelning g(x,y): en puff runt (0.5,1).
g = @(x,y) double((x-0.5).^2 + (y-1).^2 < 0.1^2);


%% Studera hur diffusionstalet c påverkar spridningen
% -------------------------------------------------------------
% Vi väljer några olika värden på c och kör en separat simulering för varje.
c_values     = [0.001, 0.01, 0.05];
num_c        = numel(c_values);

% Vi sparar den slutliga densiteten U för varje c i en cell-array.
U_final_all  = cell(num_c, 1);

for ic = 1:num_c
    c = c_values(ic);
    fprintf('Kör simulering med c = %.4f ...\n', c);

    % Kör icke-geografisk slumpvandring.
    %   frames:  bildrutor för animeringen
    %   U:       M x M x (N+1)-array med MC-approximation av u(x,y,t)
    %   xMesh,yMesh: gridpunkter (samma för alla c)
    [frames, U, xMesh, yMesh] = animera_slumpvandring( ...
        K, sample_fun, sample_dist, v, g, c, N, M, dt);

    % Visa animation
    figure('Name', sprintf('Animation, c = %.4f', c));
    movie(gcf, frames, 1, 15);    % 1 repetition, 15 fps

    % Spara slutlig densitet u(x,y,t_end) för denna c
    U_final_all{ic} = U(:,:,end);
end


%% Kvantitativ analys: mät spridning (standardavvikelse i rummet)
% -------------------------------------------------------------
% Vi tolkar U_final som en diskret täthet på gridet xMesh,yMesh och
% beräknar:
%   - total "massa"
%   - tyngdpunktskoordinater (x_mean, y_mean)
%   - standardavvikelse i x- och y-led (sigma_x, sigma_y)
%   - en total spridning measure = sqrt(sigma_x^2 + sigma_y^2)
% för varje värde på c.

spread = zeros(num_c, 1);   % här lagrar vi spridningen för varje c

for ic = 1:num_c
    U_final = U_final_all{ic};

    % Total massa (integral av densiteten över hela rummet)
    total_mass = sum(U_final(:));

    % Tyngdpunktskoordinater
    x_mean = sum(sum(U_final .* xMesh)) / total_mass;
    y_mean = sum(sum(U_final .* yMesh)) / total_mass;

    % Standardavvikelse i x- och y-led
    sigma_x = sqrt( sum(sum(U_final .* (xMesh - x_mean).^2)) / total_mass );
    sigma_y = sqrt( sum(sum(U_final .* (yMesh - y_mean).^2)) / total_mass );

    % Total spridning (“radien” i standardavvikelse- mening)
    spread(ic) = sqrt(sigma_x^2 + sigma_y^2);
end

% Plotta spridning som funktion av diffusionstalet c
figure('Name','Kvantitativ spridning vs c');
plot(c_values, spread, 'o-', 'LineWidth', 2);
xlabel('Diffusionstalet c');
ylabel('Spridning (samlad standardavvikelse)');
title('Hur diffusionstalet c påverkar spridningen');
grid on;


%% Plotta slutlig densitet för varje c (visuell jämförelse)
% -------------------------------------------------------------
figure('Name','Slutlig densitet för olika c');

for ic = 1:num_c
    subplot(1, num_c, ic);
    U_final = U_final_all{ic};
    contourf(xMesh, yMesh, U_final, 20);
    colorbar;
    axis equal tight;
    title(sprintf('c = %.3f, t = %.2f', c_values(ic), N*dt));
    xlabel('x'); ylabel('y');
end

sgtitle('Monte Carlo-approximation av \rho(x,y,t) för olika diffusionstal c');


%% Geografisk version: animera_slumpvandring_geo
% -------------------------------------------------------------
%
% Vi använder samma vindfält v och g, men nu plottas resultatet på karta.

do_geo = true; 

if do_geo
    c_geo = 0.001;
    fprintf('\nKör GEO-simulering med c = %.4f ...\n', c_geo);

    [frames_geo, U_geo, xMesh_geo, yMesh_geo] = animera_slumpvandring_geo( ...
        K, sample_fun, sample_dist, v, g, c_geo, N, M, dt);

    figure('Name', sprintf('Geo-animation, c = %.4f', c_geo));
    movie(gcf, frames_geo, 1, 15);

    % Slutlig densitet i geo-versionen
    U_end_geo = U_geo(:,:,end);
    figure('Name','Slutlig densitet – geo');
    contourf(xMesh_geo, yMesh_geo, U_end_geo, 20);
    colorbar;
    title(sprintf('Geo: c = %.3f, t = %.2f', c_geo, N*dt));
    xlabel('x'); ylabel('y');
end

