%% 0. Calentamiento: el espectro de una estrella (versión MATLAB)
% Mismos pasos que el cuaderno de Python 00_calentamiento_cuerpo_negro.
% Problema: ¿a qué longitud de onda emite más una estrella de temperatura T?
% Ecuaciones: ley de Planck  B(lambda,T) = 2 h c^2 / lambda^5 / (exp(h c / (lambda kB T)) - 1)
%             ley de Wien    lambda_max * T = 2.898e-3 m K
clear; close all;

%% Paso 1: constantes físicas en SI (valores exactos del SI 2019)
h  = 6.62607015e-34;     % J s
c  = 299792458;          % m/s
kB = 1.380649e-23;       % J/K
bWien = 2.897771955e-3;  % m K
fprintf('h = %.4e J s,  c = %.4e m/s,  kB = %.4e J/K\n', h, c, kB);

%% Paso 2: la ley de Planck como función anónima. lam en METROS (puede ser un vector), T en kelvin
% Las operaciones elemento a elemento llevan punto: .* ./ .^
planck = @(lam, T) 2*h*c^2 ./ lam.^5 ./ expm1(h*c ./ (lam*kB*T));
fprintf('B(500 nm, 5772 K) = %.4g W m^-3 sr^-1\n', planck(500e-9, 5772));

%% Paso 3: bucle frente a vector. Misma respuesta; el vector es más rápido
lam_nm = linspace(100, 3000, 3000);   % nm
lam = lam_nm * 1e-9;                  % ¡a metros!
tic; B_bucle = zeros(size(lam));
for k = 1:numel(lam)
    B_bucle(k) = planck(lam(k), 5772);
end
t_bucle = toc;
tic; B_vector = planck(lam, 5772); t_vector = toc;
fprintf('bucle: %.2f ms   vectorizado: %.3f ms   diferencia máxima: %.1e\n', ...
        1e3*t_bucle, 1e3*t_vector, max(abs(B_bucle - B_vector) ./ B_vector));

%% Paso 4: dibujar el espectro de tres estrellas
T = [3500, 5772, 10000];
nombres = {'enana roja, 3500 K', 'Sol, 5772 K', 'estrella A, 10 000 K'};
figure; hold on;
for k = 1:numel(T)
    plot(lam_nm, planck(lam, T(k)));
end
set(gca, 'YScale', 'log'); ylim([1e8 1e16]); grid on;
xlabel('longitud de onda (nm)'); ylabel('B_\lambda (W m^{-3} sr^{-1})');
legend(nombres);

%% Paso 5: máximo numérico y comparación con Wien
for k = 1:numel(T)
    [~, i] = max(planck(lam, T(k)));
    fprintf('%-22s: numérico %6.1f nm   Wien %6.1f nm\n', nombres{k}, lam_nm(i), bWien / T(k) * 1e9);
end

%% Paso 6 (para ver el error): ¿qué pasa si olvidamos convertir nm a m?
fprintf('planck(500, 5772) = %g  <- sin sentido físico\n', planck(500, 5772));
