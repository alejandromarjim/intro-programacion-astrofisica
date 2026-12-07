%% 3. Errores correlacionados y dos parámetros: covarianza y contornos (versión MATLAB)
% Mismos pasos que el cuaderno de Python 03_cefeidas_covarianza_dos_parametros.
% Ecuaciones:  C_ij = sigma_i^2 delta_ij + sigma_b^2
%              chi2(mu, a) = r' * inv(C) * r,   r = m - (a (log10 P - 1) + b + mu)
clear; close all;

%% Datos (dado)
if exist(fullfile('datos', 'cefeidas_galaxia.txt'), 'file'), DATOS = 'datos'; else, DATOS = fullfile('..', 'datos'); end
fid = fopen(fullfile(DATOS, 'cefeidas_galaxia.txt'));
col = textscan(fid, '%f %f %f', 'CommentStyle', '#'); fclose(fid);
logP = col{1}; m = col{2}; sigma = col{3};
N = numel(m); b = -4.05; sigma_b = 0.10;

%% Paso 1: construir la matriz de covarianza
C_diag = diag(sigma.^2);                       % solo errores independientes
C = C_diag + sigma_b^2 * ones(N);              % + error común en todos los elementos
fprintf('size(C) = %dx%d   C(1,1) = %.4f   C(1,2) = %.4f\n', size(C, 1), size(C, 2), C(1,1), C(1,2));

%% Paso 2: invertir UNA vez y comprobar
Cinv = inv(C);
Cinv_diag = inv(C_diag);
fprintf('max |C*Cinv - I| = %.1e\n', max(max(abs(C*Cinv - eye(N)))));

%% Paso 3: chi^2 con matrices. En MATLAB * ES el producto matricial; .* es elemento a elemento
residuos = @(mu, a) m - (a*(logP - 1) + b + mu);
chi2 = @(mu, a, Ci) residuos(mu, a)' * Ci * residuos(mu, a);
fprintf('chi2(29.4, -2.43): completa %.2f   diagonal %.2f\n', chi2(29.4, -2.43, Cinv), chi2(29.4, -2.43, Cinv_diag));

%% Paso 4: rejilla 2D. Fila i = valor de mu, columna j = valor de a
mus = linspace(28.9, 29.9, 201);
as_ = linspace(-2.9, -2.0, 181);
G = zeros(numel(mus), numel(as_)); G_diag = G;
for i = 1:numel(mus)
    for j = 1:numel(as_)
        G(i, j) = chi2(mus(i), as_(j), Cinv);
        G_diag(i, j) = chi2(mus(i), as_(j), Cinv_diag);
    end
end
[~, k] = min(G(:)); [i, j] = ind2sub(size(G), k);
fprintf('mínimo de la rejilla: mu = %.3f, a = %.3f, chi2 = %.2f\n', mus(i), as_(j), G(i, j));

%% Paso 5: afinar el mínimo con fminsearch
p = fminsearch(@(p) chi2(p(1), p(2), Cinv), [mus(i), as_(j)]);
p_d = fminsearch(@(p) chi2(p(1), p(2), Cinv_diag), [mus(i), as_(j)]);
fprintf('C completa: mu = %.4f, a = %.4f, chi2_min = %.2f\n', p(1), p(2), chi2(p(1), p(2), Cinv));
fprintf('C diagonal: mu = %.4f, a = %.4f, chi2_min = %.2f\n', p_d(1), p_d(2), chi2(p_d(1), p_d(2), Cinv_diag));

%% Paso 6: contornos de 1, 2 y 3 sigma (dos parámetros: 2.30, 6.18, 11.83)
niveles = [2.30 6.18 11.83];
figure; contourf(as_, mus, G - min(G(:)), [0 niveles]); hold on;
contour(as_, mus, G_diag - min(G_diag(:)), niveles, 'r--');
plot(p(2), p(1), 'w+', 'MarkerSize', 12, 'LineWidth', 2);
xlabel('pendiente a'); ylabel('\mu'); title('azul: C completa;  rojo: solo diagonal');

%% Paso 7: error de cada parámetro con el perfil (mínimo por filas o columnas) y Delta chi^2 = 1
nombres = {'completa', 'diagonal'}; Gs = {G, G_diag};
for k = 1:2
    perfil_mu = min(Gs{k}, [], 2); perfil_a = min(Gs{k}, [], 1);
    dmu = mus(perfil_mu - min(perfil_mu) <= 1); da = as_(perfil_a - min(perfil_a) <= 1);
    fprintf('C %s: mu en [%.3f, %.3f] (±%.3f);  a en [%.3f, %.3f] (±%.3f)\n', nombres{k}, ...
            min(dmu), max(dmu), (max(dmu) - min(dmu))/2, min(da), max(da), (max(da) - min(da))/2);
end

%% Paso 8: comparación con el valor usado en la simulación (mu = 29.40)
for k = 1:2
    perfil_mu = min(Gs{k}, [], 2); dmu = mus(perfil_mu - min(perfil_mu) <= 1);
    [~, ii] = min(perfil_mu);
    fprintf('C %s: (mu - mu_verdadero) / error = %+.1f\n', nombres{k}, (mus(ii) - 29.40) / ((max(dmu) - min(dmu))/2));
end
