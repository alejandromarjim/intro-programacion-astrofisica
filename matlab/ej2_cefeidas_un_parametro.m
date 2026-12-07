%% 2. ¿A qué distancia está esta galaxia? Leer datos y ajustar un parámetro con chi^2 (versión MATLAB)
% Mismos pasos que el cuaderno de Python 02_cefeidas_un_parametro.
% Ecuaciones:  M = a (log10 P - 1) + b,   m_th = M + mu
%              chi2(mu) = sum(((m - m_th) ./ sigma).^2)
clear; close all;

%% Paso 1: leer el fichero (las líneas que empiezan por # son comentarios)
if exist(fullfile('datos', 'cefeidas_galaxia.txt'), 'file'), DATOS = 'datos'; else, DATOS = fullfile('..', 'datos'); end
fid = fopen(fullfile(DATOS, 'cefeidas_galaxia.txt'));
col = textscan(fid, '%f %f %f', 'CommentStyle', '#');
fclose(fid);
logP = col{1}; m = col{2}; sigma = col{3};
fprintf('%d cefeidas;  log10 P de %.2f a %.2f;  sigma de %.2f a %.2f mag\n', ...
        numel(logP), min(logP), max(logP), min(sigma), max(sigma));

%% Paso 2: dibujar SIEMPRE los datos primero. En magnitudes, más brillante = más arriba
figure; errorbar(logP, m, sigma, 'o'); set(gca, 'YDir', 'reverse'); grid on;
xlabel('log_{10}(P/días)'); ylabel('magnitud aparente m');

%% Paso 3: el modelo y la función chi^2
a = -2.43; b = -4.05;                          % relación de Leavitt calibrada (dada)
m_modelo = @(logP, mu) a*(logP - 1) + b + mu;
chi2 = @(mu) sum(((m - m_modelo(logP, mu)) ./ sigma).^2);
fprintf('chi2(mu = 29) = %.1f    chi2(mu = 29.5) = %.1f\n', chi2(29), chi2(29.5));

%% Paso 4: barrido en una rejilla de mu y mínimo
mus = 29.0:0.0005:29.8;
chis = arrayfun(chi2, mus);
[chi2_min, i] = min(chis);
mu_min = mus(i);
fprintf('mejor ajuste: mu = %.4f,  chi2_min = %.2f\n', mu_min, chi2_min);

%% Paso 5: error con Delta chi^2 = 1 (rejilla y fzero a cada lado)
dentro = mus(chis <= chi2_min + 1);
fprintf('rejilla:  mu entre %.4f y %.4f\n', min(dentro), max(dentro));
g = @(mu) chi2(mu) - (chi2_min + 1);
mu_izq = fzero(g, [mu_min - 0.5, mu_min]);
mu_der = fzero(g, [mu_min, mu_min + 0.5]);
fprintf('fzero:    mu = %.4f -%.4f +%.4f\n', mu_min, mu_min - mu_izq, mu_der - mu_min);
figure; plot(mus, chis - chi2_min); hold on; plot([mus(1) mus(end)], [1 1], 'r--'); grid on;
xlim([mu_min - 0.12, mu_min + 0.12]); ylim([-0.5 12]); xlabel('\mu'); ylabel('\chi^2 - \chi^2_{min}');

%% Paso 6: comprobación analítica (media ponderada)
w = 1 ./ sigma.^2;
mu_analitico = sum(w .* (m - m_modelo(logP, 0))) / sum(w);
sigma_analitico = 1 / sqrt(sum(w));
fprintf('analítico: mu = %.4f ± %.4f\n', mu_analitico, sigma_analitico);

%% Paso 7: bondad del ajuste y distancia
nu = numel(m) - 1;
fprintf('chi2_min / nu = %.1f / %d = %.2f\n', chi2_min, nu, chi2_min / nu);
d_Mpc = 10^(mu_min/5 + 1) / 1e6;
sigma_d = d_Mpc * log(10) / 5 * sigma_analitico;
fprintf('distancia: %.2f ± %.2f Mpc\n', d_Mpc, sigma_d);

%% Paso 8: residuos
figure; errorbar(logP, m - m_modelo(logP, mu_min), sigma, 'o'); hold on;
plot([min(logP) max(logP)], [0 0], 'r'); grid on;
xlabel('log_{10}(P/días)'); ylabel('m - m_{th} (mag)');
