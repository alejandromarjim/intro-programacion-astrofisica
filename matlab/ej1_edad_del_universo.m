%% 1. ¿Qué edad tiene el universo? Integración numérica (versión MATLAB)
% Mismos pasos que el cuaderno de Python 01_edad_del_universo.
% Ecuaciones:  E(z) = sqrt(Om (1+z)^3 + Ok (1+z)^2 + OL),   Ok = 1 - Om - OL
%              t_retro(z) = (1/H0) * integral_0^z dz' / ((1+z') E(z'))
%              edad t0 = t_retro(z -> inf).  Comprobación: Einstein-de Sitter, t0 = (2/3)(1/H0)
clear; close all;

%% Paso 1: unidades. 1/H0 en Gaños, con H0 = 100 h km/s/Mpc
Mpc_km = 3.0856775814913673e19;        % 1 Mpc en km
Gano_s = 1e9 * 365.25 * 86400;         % mil millones de años (julianos) en segundos
tiempo_hubble = @(h) 1 ./ (100*h / Mpc_km) / Gano_s;
fprintf('1/H0 = %.2f Gaños para h = 0.7\n', tiempo_hubble(0.7));

%% Paso 2: E(z) y el integrando. Los parámetros van como argumentos
E = @(z, Om, OL) sqrt(Om*(1+z).^3 + (1-Om-OL)*(1+z).^2 + OL);
integrando = @(z, Om, OL) 1 ./ ((1+z) .* E(z, Om, OL));
fprintf('E(0) = %g (debe dar 1)\n', E(0, 0.3, 0.7));

%% Paso 3: integrar con integral (el equivalente de quad). Acepta Inf como límite
t_retro = @(z, h, Om, OL) tiempo_hubble(h) * integral(@(x) integrando(x, Om, OL), 0, z);
edad = @(h, Om, OL) t_retro(Inf, h, Om, OL);

%% Paso 4: COMPROBACIÓN con el caso analítico (Einstein-de Sitter)
h = 0.7;
fprintf('EdS numérico: %.4f Gaños   analítico 2/3 · 1/H0: %.4f Gaños\n', edad(h, 1, 0), 2/3*tiempo_hubble(h));

%% Paso 5: el modelo estándar y con parámetros de Planck
fprintf('LCDM (h = 0.7, Om = 0.3):     %.2f Gaños\n', edad(0.7, 0.3, 0.7));
fprintf('LCDM (h = 0.674, Om = 0.315): %.2f Gaños\n', edad(0.674, 0.315, 0.685));

%% Paso 6: t_retro(z) para muchos z con un bucle (arrayfun) y gráfica
zs = linspace(0, 6, 300);
modelos = {0.3, 0.7, '\Lambda CDM (\Omega_M = 0.3, \Omega_\Lambda = 0.7)';
           0.3, 0.0, 'solo materia (\Omega_M = 0.3)';
           1.0, 0.0, 'Einstein-de Sitter (\Omega_M = 1)'};
figure; hold on; grid on;
for k = 1:size(modelos, 1)
    Om = modelos{k, 1}; OL = modelos{k, 2};
    t = arrayfun(@(z) t_retro(z, h, Om, OL), zs);   % una integral por cada z
    plot(zs, t);
end
yline_x = [0 6]; plot(yline_x, [10 10], 'k--');
xlabel('redshift z'); ylabel('tiempo de retrospección (Gaños)');
legend(modelos{:, 3}, 'Location', 'southeast');

%% Paso 7: versión rápida con cumtrapz (una integral acumulada en una rejilla fina)
zf = linspace(0, 6, 3001);
t_rapido = tiempo_hubble(h) * cumtrapz(zf, integrando(zf, 0.3, 0.7));
fprintf('t_retro(z=6): integral %.4f   trapecios %.4f Gaños\n', t_retro(6, h, 0.3, 0.7), t_rapido(end));

%% Paso 8: problema inverso con fzero (el equivalente de brentq)
f = @(z) t_retro(z, h, 0.3, 0.7) - 10;
z10 = fzero(f, [0.01 20]);           % intervalo en el que f cambia de signo
fprintf('La luz salió hace 10 Gaños de las galaxias con z = %.3f\n', z10);
fprintf('Edad del universo entonces: %.2f Gaños\n', edad(h, 0.3, 0.7) - 10);
