%% 4. Muestrear en vez de barrer: una cadena de Metropolis (versión MATLAB)
% Mismos pasos que el cuaderno de Python 04_mcmc_metropolis.
% Regla: se propone theta' = theta + delta y se acepta con probabilidad
%        min(1, exp(-(chi2(theta') - chi2(theta)) / 2))
% Nota: MATLAB y numpy usan generadores aleatorios distintos; los números no coinciden
% exactamente con los del cuaderno de Python, pero sí dentro de los errores.
clear; close all;

%% Datos y chi^2 del ejemplo 3 (dado)
if exist(fullfile('datos', 'cefeidas_galaxia.txt'), 'file'), DATOS = 'datos'; else, DATOS = fullfile('..', 'datos'); end
fid = fopen(fullfile(DATOS, 'cefeidas_galaxia.txt'));
col = textscan(fid, '%f %f %f', 'CommentStyle', '#'); fclose(fid);
logP = col{1}; m = col{2}; sigma = col{3};
N = numel(m); b = -4.05; sigma_b = 0.10;
Cinv = inv(diag(sigma.^2) + sigma_b^2 * ones(N));
res = @(th) m - (th(2)*(logP - 1) + b + th(1));
chi2 = @(th) res(th)' * Cinv * res(th);

%% Paso 1: preparar la cadena
rng(2026);                         % semilla: el mismo resultado cada vez
n_pasos = 20000;
paso = [0.08, 0.10];               % tamaño del salto en (mu, a)
theta = [29.0, -2.0];              % punto inicial, lejos a propósito
c_actual = chi2(theta);
cadena = zeros(n_pasos, 2);
aceptados = 0;

%% Paso 2: el bucle de Metropolis
for k = 1:n_pasos
    propuesta = theta + paso .* randn(1, 2);
    c_prop = chi2(propuesta);
    if rand() < exp(-(c_prop - c_actual) / 2)    % si chi2 baja, exp(...) > 1: siempre acepta
        theta = propuesta; c_actual = c_prop;
        aceptados = aceptados + 1;
    end
    cadena(k, :) = theta;                        % si se rechaza, se repite el punto actual
end
fprintf('fracción aceptada: %.2f   (conviene entre 0.25 y 0.5)\n', aceptados / n_pasos);

%% Paso 3: traza de la cadena (quemado al principio)
figure;
subplot(2, 1, 1); plot(cadena(:, 1)); ylabel('\mu'); xlim([0 3000]); hold on; plot([500 500], ylim, 'r--');
subplot(2, 1, 2); plot(cadena(:, 2)); ylabel('a'); xlim([0 3000]); xlabel('paso'); hold on; plot([500 500], ylim, 'r--');

%% Paso 4: quitar el quemado, histogramas y percentiles 16, 50, 84
buena = cadena(501:end, :);
nombres = {'mu', 'a'};
figure;
for col_i = 1:2
    x = sort(buena(:, col_i));
    p = x(round([0.16 0.50 0.84] * numel(x)));   % percentiles sin necesitar toolboxes
    [cuentas, centros] = hist(x, 50);              % hist funciona en MATLAB y en Octave
    dx = centros(2) - centros(1);
    subplot(1, 2, col_i); bar(centros, cuentas / (sum(cuentas) * dx), 1); xlabel(nombres{col_i});
    fprintf('%3s: %.3f -%.3f +%.3f\n', nombres{col_i}, p(2), p(2) - p(1), p(3) - p(2));
end
