%% VERIFICACIÓN NUMÉRICA: ALLEN-CAHN 1D (proyecto ICF130)
%  Parte A: convergencia de malla frente a la solución exacta.
%  Parte B: anclaje de malla (grid pinning) con fuerza impulsora.
%  Requiere MATLAB R2019b o posterior (usa tiledlayout).

set(groot, 'defaultAxesFontSize', 12, 'defaultLegendFontSize', 10, ...
    'defaultLineLineWidth', 1.8, 'defaultAxesLineWidth', 1.0, ...
    'defaultAxesBox', 'on');
guardar_figuras = false;     % true -> exporta PNG a 300 dpi

%% 1. PARÁMETROS FÍSICOS
L   = 10.0;      % Longitud del dominio [0, L]
M   = 1.0;       % Movilidad cinética
eps = 0.15;      % Parámetro de gradiente (espesor interfacial ~ sqrt(2)*eps)
x0  = L/2;       % Posición de la interfase
dx_max = sqrt(2)*eps/3;   % Criterio de resolución interfacial

fprintf('=== PARÁMETROS FÍSICOS ===\n');
fprintf('L = %.2f | M = %.2f | eps = %.3f | dx_max = %.4f\n\n', L, M, eps, dx_max);

%% =====================================================================
%  PARTE A: ESTUDIO DE CONVERGENCIA DE MALLA
%% =====================================================================
Nlista       = [101 201 401 801];
r_fourier    = 0.2;          % Número de Fourier difusivo constante
t_final      = 25.0;         % Tiempo suficiente para alcanzar el estado estacionario
factor_ancho = 1.8;          % Perturbación inicial del ancho de la interfase

nM      = numel(Nlista);
dxs     = zeros(1, nM);
errL2   = zeros(1, nM);
errLinf = zeros(1, nM);
mallas  = cell(1, nM);
perfiles = cell(1, nM);
errores  = cell(1, nM);

fprintf('=== PARTE A: CONVERGENCIA ESPACIAL (r = %.2f constante) ===\n', r_fourier);
for k = 1:nM
    N  = Nlista(k);
    x  = linspace(0, L, N)';
    dx = x(2) - x(1);

    dt      = r_fourier * dx^2 / (M * eps^2);   % r = M*eps^2*dt/dx^2
    n_pasos = ceil(t_final / dt);

    % Condición inicial: interfase con ancho perturbado (antisimétrica en x0)
    phi = tanh((x - x0) / (sqrt(2) * eps * factor_ancho));

    for n = 1:n_pasos
        phi = paso_euler_1D(phi, dx, dt, M, eps, 0);
    end

    % Comparación con la solución analítica estacionaria
    phi_ex = tanh((x - x0) / (sqrt(2) * eps));
    e = phi - phi_ex;

    errL2(k)   = sqrt(trapz(x, e.^2));      % Norma L2 continua (trapecio)
    errLinf(k) = max(abs(e));               % Norma del máximo
    dxs(k)     = dx;
    mallas{k}  = x;  perfiles{k} = phi;  errores{k} = e;
end

% Órdenes de convergencia observados entre mallas consecutivas
p_L2   = log(errL2(1:end-1)   ./ errL2(2:end))   ./ log(dxs(1:end-1) ./ dxs(2:end));
p_Linf = log(errLinf(1:end-1) ./ errLinf(2:end)) ./ log(dxs(1:end-1) ./ dxs(2:end));

fprintf('%6s %10s %11s %8s %12s %12s %8s %8s\n', ...
    'N', 'dx', 'dx/dx_max', 'Cumple', 'Error L2', 'Error Linf', 'p_L2', 'p_Linf');
for k = 1:nM
    if k == 1, pa = NaN; pb = NaN; else, pa = p_L2(k-1); pb = p_Linf(k-1); end
    cumple = 'NO'; if dxs(k) <= dx_max, cumple = 'SI'; end
    fprintf('%6d %10.5f %11.3f %8s %12.4e %12.4e %8.3f %8.3f\n', ...
        Nlista(k), dxs(k), dxs(k)/dx_max, cumple, errL2(k), errLinf(k), pa, pb);
end
fprintf('\nOrden de convergencia medio (mallas que cumplen el criterio): p_L2 = %.3f\n\n', ...
    mean(p_L2(2:end)));

% ----- FIGURA 1: Perfiles, errores puntuales y convergencia log-log -----
fig1 = figure('Name', 'Convergencia de malla 1D', 'Position', [40 80 1500 470], 'Color', 'w');
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
marc  = {'s', 'o', '^', 'd'};
cols  = lines(nM);

% (a) Perfil numérico vs analítico (zoom en la interfase)
nexttile; hold on; grid on;
xf = linspace(x0-1.2, x0+1.2, 600);
plot(xf, tanh((xf - x0)/(sqrt(2)*eps)), 'k-', 'LineWidth', 2.4, ...
    'DisplayName', 'Solución exacta (tanh)');
for k = 1:nM
    m = abs(mallas{k} - x0) <= 1.2;
    plot(mallas{k}(m), perfiles{k}(m), marc{k}, 'Color', cols(k,:), ...
        'MarkerSize', 6 + (nM-k), 'MarkerFaceColor', 'none', ...
        'DisplayName', ['N = ' num2str(Nlista(k))]);
end
xlabel('Posición x'); ylabel('\phi(x)');
title('Perfil estacionario: numérico vs. exacto');
legend('Location', 'northwest');

% (b) Error puntual
nexttile; hold on; grid on;
for k = 1:nM
    m = abs(mallas{k} - x0) <= 2.5;
    plot(mallas{k}(m), errores{k}(m), 'Color', cols(k,:), ...
        'DisplayName', ['N = ' num2str(Nlista(k))]);
end
xlabel('Posición x'); ylabel('\phi_{num} - \phi_{exacta}');
title('Error puntual en la zona interfacial');
legend('Location', 'best');

% (c) Convergencia log-log
nexttile; hold on; grid on;
loglog(dxs, errL2,   'o-', 'MarkerSize', 8, 'MarkerFaceColor', [0 0.45 0.74], ...
    'DisplayName', '||e||_{L_2}');
loglog(dxs, errLinf, 's-', 'MarkerSize', 8, 'MarkerFaceColor', [0.85 0.33 0.1], ...
    'DisplayName', '||e||_{\infty}');
ref = errL2(1) * (dxs / dxs(1)).^2;
loglog(dxs, ref, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Pendiente 2: O(\Deltax^2)');
xline(dx_max, ':r', 'LineWidth', 1.5, 'Label', '\Deltax_{max}', ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log', 'YScale', 'log');
xlabel('Paso de malla \Deltax'); ylabel('Error');
title(['Convergencia espacial (p \approx ' num2str(mean(p_L2(2:end)), '%.2f') ')']);
legend('Location', 'southeast');
sgtitle('Verificación numérica: Allen-Cahn 1D frente a la solución analítica', ...
    'FontSize', 14, 'FontWeight', 'bold');
exportar_figura(fig1, 'fig1_convergencia_malla', guardar_figuras);

%% =====================================================================
%  PARTE B: GRID PINNING (ANCLAJE DE MALLA)
%% =====================================================================
% Se añade una fuerza impulsora (subenfriamiento) que rompe la simetría de
% los pozos:   f(phi) = (1/4)(phi^2-1)^2 - lambda*U*(phi - phi^3/3)
% (el signo se escoge para que la fase phi = +1, "sólido", sea la favorecida).
% Para una interfase plana existe una onda viajera exacta con velocidad
%       v = sqrt(2)*eps*M*lambda*U
% En mallas gruesas aparece la barrera de Peierls-Nabarro discreta y la
% interfase queda anclada (v_numérica = 0) aunque la fuerza sea no nula.

lambda  = 1.0;
U       = 0.20;                 % Subenfriamiento adimensional
h_tilt  = lambda * U;
v_teo   = sqrt(2) * eps * M * h_tilt;
T_pin   = 40.0;
x0_pin  = 3.0;
N_pin   = [201 21 11];          % dx = 0.05, 0.5, 1.0

fprintf('=== PARTE B: GRID PINNING ===\n');
fprintf('Fuerza impulsora lambda*U = %.2f | v_teórica = %.4f | desplazamiento esperado en T = %.2f\n', ...
    h_tilt, v_teo, v_teo*T_pin);

tray_t = cell(1, numel(N_pin));  tray_x = cell(1, numel(N_pin));
perf_x = cell(1, numel(N_pin));  perf_p = cell(1, numel(N_pin));
for k = 1:numel(N_pin)
    [t, xint, xg, pg, dxk] = trayectoria_interfase(N_pin(k), L, M, eps, h_tilt, x0_pin, T_pin, 0.2);
    tray_t{k} = t;  tray_x{k} = xint;  perf_x{k} = xg;  perf_p{k} = pg;
    desp = xint(end) - xint(1);
    % El estado se decide con la velocidad en la segunda mitad de la corrida,
    % para no contar el reajuste inicial de la interfase a la malla.
    mitad  = t >= T_pin/2;  xm = xint(mitad);
    v_fin  = (xm(end) - xm(1)) / (T_pin/2);
    estado = 'LIBRE (se mueve)'; if abs(v_fin) < 0.15*v_teo, estado = 'ANCLADA (grid pinning)'; end
    fprintf('N = %4d | dx = %.3f | dx/dx_max = %6.2f | desplazamiento = %7.4f | %s\n', ...
        N_pin(k), dxk, dxk/dx_max, desp, estado);
end
fprintf('\n');

% ----- FIGURA 2: Trayectorias y perfiles finales -----
fig2 = figure('Name', 'Grid pinning 1D', 'Position', [60 100 1200 470], 'Color', 'w');
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
cols2 = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];

nexttile; hold on; grid on;
for k = 1:numel(N_pin)
    dxk = L/(N_pin(k)-1);
    plot(tray_t{k}, tray_x{k} - tray_x{k}(1), 'Color', cols2(k,:), ...
        'DisplayName', ['\Deltax = ' num2str(dxk, '%.2f') ' (\Deltax/\Deltax_{max} = ' ...
        num2str(dxk/dx_max, '%.1f') ')']);
end
plot([0 T_pin], [0 v_teo*T_pin], 'k--', 'LineWidth', 1.6, ...
    'DisplayName', 'Teoría: v = \surd2 \epsilon M \lambda U');
xlabel('Tiempo t'); ylabel('Desplazamiento de la interfase  x_{int}(t) - x_{int}(0)');
title('Migración de la interfase: malla fina vs. gruesa');
legend('Location', 'northwest');

nexttile; hold on; grid on;
for k = 1:numel(N_pin)
    plot(perf_x{k}, perf_p{k}, '-o', 'Color', cols2(k,:), 'MarkerSize', 5, ...
        'DisplayName', ['N = ' num2str(N_pin(k))]);
end
xlim([0 8]); ylim([-1.25 1.25]);
xlabel('Posición x'); ylabel('\phi(x, t_{final})');
title(['Perfiles en t = ' num2str(T_pin) ' (interfase inicial en x = ' num2str(x0_pin) ')']);
legend('Location', 'northeast');
sgtitle('Anclaje de malla (grid pinning) al violar \Deltax \leq \surd2\epsilon/3', ...
    'FontSize', 14, 'FontWeight', 'bold');
exportar_figura(fig2, 'fig2_grid_pinning', guardar_figuras);

%% =====================================================================
%  FUNCIONES AUXILIARES
%% =====================================================================
function phi = paso_euler_1D(phi, dx, dt, M, eps, h)
% Un paso de Forward Euler para Allen-Cahn 1D con Neumann (nodos fantasma).
%   h = lambda*U : fuerza impulsora (h = 0 -> potencial simétrico)
    N    = numel(phi);
    pg   = [phi(2); phi; phi(N-1)];                    % nodos fantasma (reflexión)
    d2   = (pg(3:end) - 2*phi + pg(1:end-2)) / dx^2;   % Laplaciano 3 puntos
    fpr  = phi.^3 - phi - h*(1 - phi.^2);              % f'(phi) con asimetría
    phi  = phi + dt * M * (eps^2 * d2 - fpr);
end

function xi = posicion_interfase(x, phi)
% Posición del primer cruce por cero (interpolación lineal).
    idx = find(phi(1:end-1) .* phi(2:end) <= 0 & phi(1:end-1) ~= phi(2:end), 1);
    if isempty(idx), xi = NaN; return; end
    xi = x(idx) - phi(idx) * (x(idx+1) - x(idx)) / (phi(idx+1) - phi(idx));
end

function [t, xint, x, phi, dx] = trayectoria_interfase(N, L, M, eps, h, x0, t_final, r)
% Evoluciona una interfase "sólido (+1) a la izquierda, líquido (-1) a la
% derecha" y registra x_int(t). El paso dt respeta Von Neumann difusivo
% (r = M*eps^2*dt/dx^2) y un límite adicional por el término de reacción.
    x  = linspace(0, L, N)';  dx = x(2) - x(1);
    dt = min(r * dx^2 / (M * eps^2), 0.2 / M);
    n  = ceil(t_final / dt);  dt = t_final / n;
    phi  = -tanh((x - x0) / (sqrt(2) * eps));
    t    = (0:n) * dt;
    xint = zeros(1, n+1);
    xint(1) = posicion_interfase(x, phi);
    for k = 1:n
        phi = paso_euler_1D(phi, dx, dt, M, eps, h);
        xint(k+1) = posicion_interfase(x, phi);
    end
end

function exportar_figura(fig, nombre, guardar)
    if guardar
        try
            exportgraphics(fig, [nombre '.png'], 'Resolution', 300);
        catch
            print(fig, nombre, '-dpng', '-r300');
        end
    end
end
