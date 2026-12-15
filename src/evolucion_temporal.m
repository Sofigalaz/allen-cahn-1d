function evolucion_temporal()
%% EVOLUCIÓN TEMPORAL DE LA ECUACIÓN DE ALLEN-CAHN EN 1D
%  d(phi)/dt = M * ( eps^2 * d2(phi)/dx2 - f'(phi) )
%  f(phi)    = (1/4)*(phi^2 - 1)^2 - h*(phi - phi^3/3)
%
%  Caso A (h = 0)  : desde una mezcla desordenada se forman dominios de las
%                    dos fases, que luego se eliminan entre sí.
%  Caso B (h = 0.2): la fase +1 es más estable y su frente avanza.
%
%  Mismos parámetros y esquema que el proyecto ICF130: diferencias finitas
%  centrales de 2.º orden, Neumann con nodos fantasma y Forward Euler.
%  Variables adimensionales. Funciona en MATLAB y en GNU Octave.

close all;
guardar_figuras = true;      % exporta PNG a ../img
guardar_gif     = true;      % exporta la animación a ../img
carpeta = fullfile(fileparts(mfilename('fullpath')), '..', 'img');

%% 1. PARÁMETROS
L   = 10.0;                  % Longitud del dominio
M   = 1.0;                   % Movilidad cinética
eps = 0.15;                  % Parámetro de gradiente
N   = 301;                   % Número de nodos
x   = linspace(0, L, N)';
dx  = x(2) - x(1);
dx_max = sqrt(2)*eps/3;              % Criterio de resolución interfacial
dt_max = dx^2 / (2*M*eps^2);         % Cota difusiva de Von Neumann
dt     = 0.4 * dt_max;               % 40 % de la cota (r = 0.2)
sigma  = 2*sqrt(2)*eps/3;            % Energía de una interfase en equilibrio

fprintf('N = %d | dx = %.4f (max %.4f) | dt = %.5f (max %.5f)\n\n', ...
    N, dx, dx_max, dt, dt_max);

%% 2. CASO A: FORMACIÓN Y ELIMINACIÓN DE DOMINIOS (h = 0)
semilla = 17;                % elegida porque muestra fusiones tardías
phi0 = 0.5 * (2*ruido_uniforme(N, semilla) - 1);      % ruido en [-0.5, 0.5]
tA   = [0, logspace(-1, 3, 160)];           % tiempos guardados
[phiA, FA, tA, okA] = evolucionar(phi0, x, dt, M, eps, 0, tA);

nA = zeros(1, numel(tA));
for k = 1:numel(tA), nA(k) = contar_interfases(phiA(:,k)); end

fprintf('=== CASO A: h = 0 ===\n');
fprintf('%10s %12s %12s\n', 't', 'F', 'interfases');
for tq = [0 1 5 10 50 200 400 600 1000]
    [~, k] = min(abs(tA - tq));
    fprintf('%10.2f %12.4f %12d\n', tA(k), FA(k), nA(k));
end
fprintf('F final / sigma = %.4f (interfases: %d)\n', FA(end)/sigma, nA(end));
fprintf('F decrece en todos los pasos: %s\n\n', si_no(okA));

%% 3. CASO B: AVANCE DEL FRENTE (h = 0.2)
h    = 0.20;
x0   = 3.0;
phi0 = -tanh((x - x0) / (sqrt(2)*eps));
tB   = 0:0.5:40;
[phiB, FB, tB, okB] = evolucionar(phi0, x, dt, M, eps, h, tB);

xB = zeros(1, numel(tB));
for k = 1:numel(tB), xB(k) = posicion_interfase(x, phiB(:,k)); end
v_teo = sqrt(2)*eps*M*h;
m     = tB >= 10;                                     % sin el transitorio
p     = polyfit(tB(m), xB(m), 1);
v_num = p(1);

fprintf('=== CASO B: h = %.2f ===\n', h);
fprintf('Velocidad teórica %.5f | numérica %.5f | diferencia %.2f %%\n', ...
    v_teo, v_num, 100*(v_num - v_teo)/v_teo);
fprintf('Desplazamiento en t = %.0f: %.3f (teoría %.3f)\n', ...
    tB(end), xB(end) - xB(1), v_teo*tB(end));
fprintf('F decrece en todos los pasos: %s\n\n', si_no(okB));

%% 4. FIGURAS
azul = [42 120 214]/255;  naranjo = [235 104 52]/255;  gris = [0.45 0.45 0.45];

% ----- Figura A -----
figA = figure('Position', [40 80 1400 440], 'Color', 'w');

subplot(1, 3, 1);
lt = linspace(-1, 3, 300);                            % eje log uniforme
imagesc(x, lt, interp1(log10(tA(2:end)), phiA(:,2:end)', lt, 'linear', 'extrap'), [-1 1]);
set(gca, 'YDir', 'normal', 'YTick', -1:3, ...
    'YTickLabel', {'0.1', '1', '10', '100', '1000'});
colormap(mapa_divergente(256)); cb = colorbar; title(cb, '\phi');
xlabel('Posición x'); ylabel('Tiempo t (escala log)');
title('Evolución de las dos fases');

subplot(1, 3, 2); hold on; grid on; box on;
t_ver = [0.5 5 1000];
tonos = [0.72 0.82 0.95; 0.36 0.60 0.88; 0.05 0.22 0.50];
for j = 1:numel(t_ver)
    [~, k] = min(abs(tA - t_ver(j)));
    plot(x, phiA(:,k), 'Color', tonos(j,:), 'LineWidth', 2, ...
        'DisplayName', sprintf('t = %g', t_ver(j)));
end
ylim([-1.2 1.75]); xlabel('Posición x'); ylabel('\phi(x, t)');
title('Perfiles en tres instantes');
legend('Location', 'north', 'Orientation', 'horizontal');

subplot(1, 3, 3);
semilogx(tA(2:end), FA(2:end), 'Color', azul, 'LineWidth', 2, ...
    'DisplayName', 'F(t)'); hold on; grid on;
semilogx([0.1 1000], nA(end)*sigma*[1 1], '--', 'Color', gris, ...
    'LineWidth', 1.3, 'DisplayName', sprintf('%d interfases: %d\\sigma', nA(end), nA(end)));
xlim([0.1 1000]); ylim([0 1.05*max(FA(2:end))]);
xlabel('Tiempo t (escala log)'); ylabel('Energía libre F');
title('La energía libre siempre baja'); legend('Location', 'northeast');
exportar(figA, fullfile(carpeta, 'evolucion_dominios.png'), guardar_figuras);

% ----- Figura B -----
figB = figure('Position', [60 100 1100 440], 'Color', 'w');

subplot(1, 2, 1); hold on; grid on; box on;
t_ver = [0 20 40];
for j = 1:numel(t_ver)
    [~, k] = min(abs(tB - t_ver(j)));
    plot(x, phiB(:,k), 'Color', tonos(j,:), 'LineWidth', 2, ...
        'DisplayName', sprintf('t = %d', t_ver(j)));
end
xlim([1 7]); ylim([-1.2 1.2]); xlabel('Posición x'); ylabel('\phi(x, t)');
title('El frente avanza hacia la derecha'); legend('Location', 'northeast');

subplot(1, 2, 2); hold on; grid on; box on;
plot(tB(1:5:end), xB(1:5:end) - xB(1), 'o', 'Color', azul, 'MarkerSize', 7, ...
    'LineWidth', 1.5, 'DisplayName', 'Simulación');
plot(tB, v_teo*tB, '-', 'Color', naranjo, 'LineWidth', 2, ...
    'DisplayName', 'Teoría: v = \surd2 \epsilon M h');
xlim([0 40]); xlabel('Tiempo t'); ylabel('Desplazamiento del frente');
title('Velocidad del frente'); legend('Location', 'northwest');
exportar(figB, fullfile(carpeta, 'avance_frente.png'), guardar_figuras);

%% 5. ANIMACIÓN DEL CASO A
if guardar_gif
    archivo = fullfile(carpeta, 'evolucion_dominios.gif');
    figG = figure('Position', [80 120 800 560], 'Color', 'w');
    for k = 1:numel(tA)
        clf(figG);
        subplot(2, 1, 1); hold on; grid on; box on;
        plot(x, phiA(:,k), 'Color', azul, 'LineWidth', 2);
        xlim([0 L]); ylim([-1.2 1.2]);
        xlabel('Posición x'); ylabel('\phi(x, t)');
        title(sprintf('t = %.1f     interfases = %d', tA(k), nA(k)));
        subplot(2, 1, 2);
        semilogx(max(tA(2:max(k,2)), 0.1), FA(2:max(k,2)), 'Color', azul, 'LineWidth', 2);
        grid on; xlim([0.1 1000]); ylim([0 1.05*max(FA(2:end))]);
        xlabel('Tiempo t (escala log)'); ylabel('Energía libre F');
        drawnow;
        cuadro = getframe(figG);
        if exist('OCTAVE_VERSION', 'builtin')
            [im, mapa] = rgb2ind(cuadro.cdata);
        else
            [im, mapa] = rgb2ind(cuadro.cdata, 64);
        end
        espera = 0.08; if k == numel(tA), espera = 2.5; end
        if k == 1
            imwrite(im, mapa, archivo, 'gif', 'LoopCount', Inf, 'DelayTime', espera);
        else
            imwrite(im, mapa, archivo, 'gif', 'WriteMode', 'append', 'DelayTime', espera);
        end
    end
end

end

%% FUNCIONES
function [Phi, F, t_real, decrece] = evolucionar(phi, x, dt, M, eps, h, t_guardar)
% Integra hasta t_guardar(end) y guarda el perfil en el paso más cercano a
% cada tiempo pedido. Revisa en cada paso que F no aumente.
    dx    = x(2) - x(1);
    pasos = unique(round(t_guardar / dt));
    Phi   = zeros(numel(phi), numel(pasos));
    F     = zeros(1, numel(pasos));
    t_real = pasos * dt;
    Phi(:,1) = phi;  F(1) = energia(phi, dx, eps, h);
    F_ant = F(1);  decrece = true;  j = 2;
    for n = 1:pasos(end)
        phi = paso_euler_1D(phi, dx, dt, M, eps, h);
        Fn  = energia(phi, dx, eps, h);
        if Fn > F_ant + 1e-12, decrece = false; end
        F_ant = Fn;
        if n == pasos(j)
            Phi(:,j) = phi;  F(j) = Fn;  j = j + 1;
        end
    end
end

function phi = paso_euler_1D(phi, dx, dt, M, eps, h)
% Un paso de Forward Euler con Neumann (nodos fantasma).
    N   = numel(phi);
    pg  = [phi(2); phi; phi(N-1)];
    d2  = (pg(3:end) - 2*phi + pg(1:end-2)) / dx^2;
    fpr = phi.^3 - phi - h*(1 - phi.^2);
    phi = phi + dt * M * (eps^2 * d2 - fpr);
end

function F = energia(phi, dx, eps, h)
% Energía libre: pozo con trapecio y gradiente con diferencias entre nodos
% (la forma discreta que corresponde al Laplaciano de 3 puntos).
    f = 0.25*(phi.^2 - 1).^2 - h*(phi - phi.^3/3);
    F = dx*(sum(f) - 0.5*(f(1) + f(end))) + 0.5*eps^2*sum(diff(phi).^2)/dx;
end

function xi = posicion_interfase(x, phi)
% Primer cruce por cero, con interpolación lineal.
    i  = find(phi(1:end-1) .* phi(2:end) <= 0 & phi(1:end-1) ~= phi(2:end), 1);
    xi = x(i) - phi(i) * (x(i+1) - x(i)) / (phi(i+1) - phi(i));
end

function n = contar_interfases(phi)
    n = sum(phi(1:end-1) .* phi(2:end) < 0);
end

function u = ruido_uniforme(n, s)
% Generador congruencial de Park-Miller: da la misma condición inicial en
% MATLAB y en Octave.
    u = zeros(n, 1);
    for i = 1:n
        s = mod(16807*s, 2147483647);
        u(i) = s / 2147483647;
    end
end

function c = mapa_divergente(n)
% Azul (phi = -1), gris claro (phi = 0), rojo (phi = +1).
    base = [28 92 171; 134 182 239; 240 239 236; 240 150 148; 180 40 42]/255;
    c = interp1(linspace(0, 1, 5), base, linspace(0, 1, n)');
end

function s = si_no(b)
    if b, s = 'SI'; else, s = 'NO'; end
end

function exportar(fig, archivo, guardar)
    if guardar, print(fig, archivo, '-dpng', '-r150'); end
end
