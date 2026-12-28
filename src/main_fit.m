%% ESERCITAZIONE 10 - Fit di dati di bioimpedenza (modelli di Fricke e di Cole-Cole)
% Modellazione e Simulazione dei Sistemi Fisiologici - A.A. 2025/2026
%
%  A) 1) model_fun con il modello di Fricke, fit dei dataset Fricke_large e Fricke_small
%     2) confronto modello/dati: Re(Z), -Im(Z) in frequenza e diagramma di Cole-Cole
%  B) model_fun con il modello di Cole-Cole (4 parametri) e fit del dataset Banana
%     (+ confronto con il fit di Fricke sugli stessi dati, per mostrare il ruolo di alpha)
%
%  File richiesti: model_fun.m, obj_fun.m, cartella data/ (Banana, Fricke_large, Fricke_small)
%  Output: tabelle a video + figure PNG nella cartella figs/
%
% PROCEDIMENTO GENERALE: dalle tensioni misurate ricavo l'impedenza Z(f),
% seleziono l'intervallo di frequenze affidabile e fitto con fminsearch il
% modello di Fricke (dataset di circuiti noti, confronto con i valori veri) e
% quello di Cole-Cole (Banana, confrontato con Fricke), mostrando Re/-Im in
% frequenza e il diagramma di Cole-Cole.

clc
clear
close all

%% Impostazioni
% Procedimento: fisso impedenza strumentale in serie, guadagno e resistenza
% dell'amplificatore, soglia di errore, percorso dei dati e opzioni di
% fminsearch.
lw      = 2;
Z_HF2   = 50 + 50;      % [Ohm] impedenze di HF2LI e HF2TA, in serie al carico
G       = 1;            % [-]   guadagno dell'HF2TA
R       = 1e3;          % [Ohm] resistenza di retroazione dell'HF2TA
tol_rel = 0.1;          % soglia sull'errore relativo (solo per il messaggio finale)

addpath('data/')

% Tolleranze di fminsearch. TolX agisce sui parametri normalizzati (tutti ~1),
% TolFun sulla variazione assoluta di E. MaxIter/MaxFunEvals alti: il fit
% viene comunque rilanciato finche' i parametri non cambiano piu' (fit_ripetuto).
opts = optimset('TolX', 1e-10, 'TolFun', 1e-8, ...
                'MaxIter', 2e4, 'MaxFunEvals', 4e4, 'Display', 'off');

%% ========================= PARTE A: FRICKE =========================
% Procedimento: per ciascun dataset calcolo i parametri veri (Rinf, R0, tau)
% dai componenti del circuito, ricavo Z = -G*R*V/V_meas, tengo le frequenze
% sotto f_max e costruisco y = [Re, Im]. Parto da valori perturbati, fitto i
% parametri normalizzati con fminsearch rilanciato fino a convergenza, risalgo
% a R1, R2, C e calcolo errori relativi e residuo RMS; grafico dati e modello
% anche alle frequenze escluse.
% f_max diverso per i due dataset: in Fricke_small sopra ~1e5 Hz Im(Z) > 0
% (effetto induttivo dei cavi), che il modello di Fricke non puo' descrivere.
datasets(1) = struct('name', 'Fricke_large', 'R1', 10e3, 'R2', 10e3, 'C', 100e-9, 'V', 0.5,  'f_max', 5e5);
datasets(2) = struct('name', 'Fricke_small', 'R1', 100,  'R2', 100,  'C', 100e-9, 'V', 0.01, 'f_max', 1e5);

for k = 1:numel(datasets)
    d = datasets(k);

    S = load(d.name);
    freq   = S.freq(:).';          % .' = trasposta SENZA coniugare
    V_meas = S.V_meas(:).';

    % parametri "veri" del modello, ricavati dai componenti del circuito
    Rinf = d.R2*d.R1/(d.R2 + d.R1);
    R0   = d.R2;
    tau  = (d.R2 + d.R1)*d.C;
    true_params  = [Rinf, R0, tau];
    true_circuit = [d.R1, d.R2, d.C];

    % impedenza misurata (manuale HF2, sez. 12.4.3)
    Z = -G*R*d.V./V_meas;

    ind = isfinite(freq) & (freq < d.f_max);
    freq_fit   = freq(ind);
    Z_fit_data = Z(ind);
    y = [real(Z_fit_data), imag(Z_fit_data)];

    % stima iniziale: valori nominali perturbati (-60%, -20%, +50%)
    init_params = [0.4, 0.8, 1.5].*true_params;

    % fit su parametri normalizzati p = theta./theta0 (tutti ~1)
    scale = init_params;
    cost  = @(p) obj_fun(p.*scale, y, freq_fit, Z_HF2);
    [p_opt, E_opt, exitflag, n_run] = fit_ripetuto(cost, ones(size(scale)), opts);
    fitted_params = p_opt.*scale;

    % parametri del circuito: R0 = R2, Rinf = R1*R2/(R1+R2), tau = (R1+R2)*C
    R2_fit = fitted_params(2);
    R1_fit = fitted_params(2)*fitted_params(1)/(fitted_params(2) - fitted_params(1));
    C_fit  = fitted_params(3)/(R1_fit + R2_fit);
    fitted_circuit = [R1_fit, R2_fit, C_fit];

    err_params  = abs(fitted_params  - true_params)  ./ abs(true_params);
    err_circuit = abs(fitted_circuit - true_circuit) ./ abs(true_circuit);

    % qualita' del fit: residuo RMS relativo a |Z|
    y_model = model_fun(fitted_params, freq_fit, Z_HF2);
    n = numel(freq_fit);
    Z_model = y_model(1:n) + 1i*y_model(n+1:end);
    rms_rel = sqrt(mean(abs(Z_model - Z_fit_data).^2 ./ abs(Z_fit_data).^2));

    fprintf('\n=================== %s (Fricke) ===================\n', d.name);
    fprintf('f < %g Hz (%d punti), exitflag = %d, fminsearch lanciato %d volte, E = %.4e\n', ...
            d.f_max, n, exitflag, n_run, E_opt);
    fprintf('residuo RMS relativo |Z_mod - Z_mis|/|Z_mis| = %.2f %%\n', 100*rms_rel);

    fprintf('\n             %12s %12s %12s\n', 'Rinf [Ohm]', 'R0 [Ohm]', 'tau [s]');
    fprintf('iniziali  :  %12.4g %12.4g %12.4g\n', init_params);
    fprintf('fittati   :  %12.4g %12.4g %12.4g\n', fitted_params);
    fprintf('veri      :  %12.4g %12.4g %12.4g\n', true_params);
    fprintf('err. rel. :  %12.4g %12.4g %12.4g\n', err_params);

    fprintf('\n             %12s %12s %12s\n', 'R1 [Ohm]', 'R2 [Ohm]', 'C [F]');
    fprintf('fittati   :  %12.4g %12.4g %12.4g\n', fitted_circuit);
    fprintf('veri      :  %12.4g %12.4g %12.4g\n', true_circuit);
    fprintf('err. rel. :  %12.4g %12.4g %12.4g\n', err_circuit);
    fprintf('f_c = 1/(2*pi*tau): fit %.4g Hz, nominale %.4g Hz\n', 1/(2*pi*fitted_params(3)), 1/(2*pi*tau));

    if all(err_params <= tol_rel) && all(err_circuit <= tol_rel)
        fprintf('\n>> tutti gli errori relativi <= %.2f\n', tol_rel);
    else
        fprintf('\n>> almeno un errore relativo > %.2f (vedi report: peso della resistenza serie)\n', tol_rel);
    end

    % grafici su tutte le frequenze misurate: i punti con f >= f_max (esclusi dal
    % fit) sono disegnati in grigio e il modello viene esteso anche a quelle frequenze
    ind_all  = isfinite(freq);
    y_all    = model_fun(fitted_params, freq(ind_all), Z_HF2);
    na       = nnz(ind_all);
    Z_mod_all = y_all(1:na) + 1i*y_all(na+1:end);
    plot_fit(freq(ind_all), Z(ind_all), Z_mod_all, freq(ind_all) < d.f_max, [d.name ' - Fricke'], lw);
end

%% ========================= PARTE B: COLE-COLE (BANANA) =========================
% Procedimento: calcolo Z della banana e tengo 100 Hz - 500 kHz (fuori ci sono
% polarizzazione degli elettrodi e induttanza dei cavi). Stimo i valori
% iniziali dai dati (Rinf e R0 dagli estremi, tau dal picco di -Im), faccio un
% cambio di variabili che impone i vincoli fisici, eseguo un multi-start su tau
% e alpha e rifinisco il migliore. Fitto anche Fricke sugli stessi dati e
% confronto i residui e i due modelli nel diagramma di Cole-Cole.
S = load('Banana');
freq   = S.freq(:).';
V_meas = S.V_meas(:).';

% Tensione applicata al campione. Con V_app = 0.05 V la scala dell'impedenza
% (Re(Z) fino a ~9 kOhm, picco di -Im(Z) ~2.5 kOhm) coincide con il diagramma di
% Cole-Cole delle misure di frutta mostrato nelle slide "Fit di dati di
% bioimpedenza". V_app cambia solo la scala di Rinf e R0, non tau ne' alpha.
V_app_b = 0.05;         % [V]

Z_b = -G*R*V_app_b./V_meas;

% Intervallo di fit:
%  - sotto ~50 Hz -Im(Z) risale (polarizzazione degli elettrodi) -> escluso
%  - verso il MHz Im(Z) tende a diventare positiva (induttanza dei cavi) -> escluso
f_min_b = 100;          % [Hz]
f_max_b = 5e5;          % [Hz]

ind_all = isfinite(freq);                                  % punti mostrati nei grafici
ind_fit = ind_all & (freq >= f_min_b) & (freq < f_max_b);  % punti usati nel fit

freq_all = freq(ind_all);
Z_all    = Z_b(ind_all);
mask_fit = (freq_all >= f_min_b) & (freq_all < f_max_b);

freq_fit_b = freq(ind_fit);
Z_data_b   = Z_b(ind_fit);
y_b = [real(Z_data_b), imag(Z_data_b)];
nb_fit = numel(freq_fit_b);

% --- stima iniziale ricavata dai dati (Z_HF2 va sottratta) ---
nm = 5;
Rinf0 = max(mean(real(Z_data_b(end-nm+1:end))) - Z_HF2, 1);
R00   = max(mean(real(Z_data_b(1:nm)))         - Z_HF2, 1.1*Rinf0);
[~, i_pk] = max(-imag(Z_data_b));
tau0   = 1/(2*pi*freq_fit_b(i_pk));           % omega*tau = 1 al picco di -Im(Z)
alpha0 = 0.1;
init_params_b = [Rinf0, R00, tau0, alpha0];

% --- cambio di variabile che impone i vincoli fisici ---
% q = [log(Rinf), log(R0-Rinf), log(tau), logit(alpha)]
% -> Rinf > 0, R0 > Rinf, tau > 0, 0 < alpha < 1 per qualunque q
to_q   = @(p) [log(p(1)), log(p(2)-p(1)), log(p(3)), log(p(4)/(1-p(4)))];
from_q = @(q) [exp(q(1)), exp(q(1))+exp(q(2)), exp(q(3)), 1/(1+exp(-q(4)))];
cost_q = @(q) obj_fun(from_q(q), y_b, freq_fit_b, Z_HF2);

% --- multi-start su tau e alpha (i parametri piu' delicati) ---
E_opt_b = inf;
for tm = [0.3 1 3]
    for a0 = [0.1 0.3 0.5]
        q0 = to_q([Rinf0, R00, tau0*tm, a0]);
        [q_try, E_try] = fit_ripetuto(cost_q, q0, opts);
        if E_try < E_opt_b
            E_opt_b = E_try;  q_best = q_try;
        end
    end
end
[q_best, E_opt_b, exitflag_b, n_run_b] = fit_ripetuto(cost_q, q_best, opts);
fitted_params_b = from_q(q_best);

y_cc = model_fun(fitted_params_b, freq_fit_b, Z_HF2);
Z_cc_fit = y_cc(1:nb_fit) + 1i*y_cc(nb_fit+1:end);
rms_cc = sqrt(mean(abs(Z_cc_fit - Z_data_b).^2 ./ abs(Z_data_b).^2));

% --- per confronto: modello di Fricke (alpha = 0) sugli stessi dati ---
to_qF   = @(p) [log(p(1)), log(p(2)-p(1)), log(p(3))];
from_qF = @(q) [exp(q(1)), exp(q(1))+exp(q(2)), exp(q(3))];
cost_qF = @(q) obj_fun(from_qF(q), y_b, freq_fit_b, Z_HF2);
[qF, E_F] = fit_ripetuto(cost_qF, to_qF(init_params_b(1:3)), opts);
fitted_F_b = from_qF(qF);
y_F = model_fun(fitted_F_b, freq_fit_b, Z_HF2);
Z_F_fit = y_F(1:nb_fit) + 1i*y_F(nb_fit+1:end);
rms_F = sqrt(mean(abs(Z_F_fit - Z_data_b).^2 ./ abs(Z_data_b).^2));

fprintf('\n=================== Banana (Cole-Cole) ===================\n');
fprintf('V_app = %g V, fit su %g Hz <= f < %g Hz (%d punti)\n', V_app_b, f_min_b, f_max_b, nb_fit);
fprintf('exitflag = %d, fminsearch lanciato %d volte, E = %.4e\n', exitflag_b, n_run_b, E_opt_b);
fprintf('\n                %12s %12s %12s %12s\n', 'Rinf [Ohm]', 'R0 [Ohm]', 'tau [s]', 'alpha');
fprintf('iniziali     :  %12.4g %12.4g %12.4g %12.4f\n', init_params_b);
fprintf('Cole-Cole    :  %12.4g %12.4g %12.4g %12.4f\n', fitted_params_b);
fprintf('Fricke       :  %12.4g %12.4g %12.4g %12s\n', fitted_F_b, '(0)');
fprintf('f_c = 1/(2*pi*tau) (Cole-Cole) = %.4g Hz\n', 1/(2*pi*fitted_params_b(3)));
fprintf('residuo RMS relativo: Cole-Cole %.2f %%, Fricke %.2f %% (E_Fricke/E_ColeCole = %.1f)\n', ...
        100*rms_cc, 100*rms_F, E_F/E_opt_b);

y_model_b = model_fun(fitted_params_b, freq_all, Z_HF2);
na = numel(freq_all);
Z_model_b = y_model_b(1:na) + 1i*y_model_b(na+1:end);
plot_fit(freq_all, Z_all, Z_model_b, mask_fit, 'Banana - Cole-Cole', lw);

% confronto Fricke / Cole-Cole nel diagramma di Cole-Cole
y_F_all = model_fun(fitted_F_b, freq_all, Z_HF2);
Z_F_all = y_F_all(1:na) + 1i*y_F_all(na+1:end);
figure('Name', 'Banana - confronto Fricke vs Cole-Cole')
hold on, box on, grid on
plot(real(Z_all(mask_fit))*1e-3, -imag(Z_all(mask_fit))*1e-3, 'b.', 'MarkerSize', 12)
plot(real(Z_all(~mask_fit))*1e-3, -imag(Z_all(~mask_fit))*1e-3, '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 12)
plot(real(Z_model_b)*1e-3, -imag(Z_model_b)*1e-3, 'c-', 'LineWidth', lw)
plot(real(Z_F_all)*1e-3,   -imag(Z_F_all)*1e-3,   'r--', 'LineWidth', lw)
xlabel('Re(Z) (kOhm)'); ylabel('-Im(Z) (kOhm)'); axis equal
legend('Dati (fit)', 'Esclusi dal fit', sprintf('Cole-Cole (\\alpha = %.2f)', fitted_params_b(4)), ...
       'Fricke (\alpha = 0)', 'Location', 'best')
title('Banana: Fricke vs Cole-Cole')

%% ========================= SALVATAGGIO FIGURE =========================
% Procedimento: salvo tutte le figure in PNG nella cartella figs/.
% ogni figura viene salvata in figs/ con un nome ricavato dal suo titolo
if ~exist('figs', 'dir'), mkdir('figs'); end
figHandles = findobj('Type', 'figure');
for i = 1:length(figHandles)
    nome = regexprep(regexprep(lower(figHandles(i).Name), '[^a-z0-9]+', '_'), '^_|_$', '');
    exportgraphics(figHandles(i), fullfile('figs', [nome '.png']), 'Resolution', 200);
end

%% ========================= FUNZIONI LOCALI =========================
% Procedimento: fit_ripetuto() rilancia fminsearch dal punto trovato finche' i
% parametri non cambiano piu'; plot_fit() disegna Re/-Im in frequenza e il
% diagramma di Cole-Cole distinguendo i punti esclusi dal fit.
function [x, E, exitflag, n_run] = fit_ripetuto(cost, x0, opts)
% FIT_RIPETUTO  Rilancia fminsearch dal punto trovato finche' i parametri non
% cambiano piu' (variazione relativa < 1e-9) o fino a 20 lanci. Il simplesso di
% Nelder-Mead puo' fermarsi prima del minimo quando si "schiaccia": ripartire
% con un simplesso nuovo attorno al punto trovato risolve il problema.
x = x0;
for n_run = 1:20
    x_old = x;
    [x, E, exitflag] = fminsearch(cost, x, opts);
    if max(abs(x - x_old)./max(abs(x_old), 1e-12)) < 1e-9
        break
    end
end
end

function plot_fit(freq, Z, Zfit, mask, nome, lw)
% PLOT_FIT  Re(Z), -Im(Z) in frequenza e diagramma di Cole-Cole.
% mask: true per i punti usati nel fit, false per quelli esclusi (in grigio)
    grey = [0.6 0.6 0.6];

    figure('Name', [nome ' - Z(f)'])
    hold on, box on, grid on
    h = gobjects(0);  lab = {};
    h(end+1) = plot(freq(mask), real(Z(mask))*1e-3,  'b.', 'MarkerSize', 10);  lab{end+1} = 'Data Re';
    h(end+1) = plot(freq(mask), -imag(Z(mask))*1e-3, 'c.', 'MarkerSize', 10);  lab{end+1} = 'Data -Im';
    if any(~mask)
        h(end+1) = plot(freq(~mask), real(Z(~mask))*1e-3, '.', 'Color', grey, 'MarkerSize', 10);
        lab{end+1} = 'Esclusi dal fit';
        plot(freq(~mask), -imag(Z(~mask))*1e-3, '.', 'Color', grey, 'MarkerSize', 10);
    end
    h(end+1) = plot(freq, real(Zfit)*1e-3,  'm-', 'LineWidth', lw);  lab{end+1} = 'Fit Re';
    h(end+1) = plot(freq, -imag(Zfit)*1e-3, 'r-', 'LineWidth', lw);  lab{end+1} = 'Fit -Im';
    set(gca, 'XScale', 'log')
    xlabel('Frequency (Hz)')
    ylabel('Impedance (kOhm)')
    legend(h, lab, 'Location', 'best')
    title(nome, 'Interpreter', 'none')

    figure('Name', [nome ' - Cole-Cole'])
    hold on, box on, grid on
    h = gobjects(0);  lab = {};
    h(end+1) = plot(real(Z(mask))*1e-3, -imag(Z(mask))*1e-3, 'b.', 'MarkerSize', 12);  lab{end+1} = 'Data';
    if any(~mask)
        h(end+1) = plot(real(Z(~mask))*1e-3, -imag(Z(~mask))*1e-3, '.', 'Color', grey, 'MarkerSize', 12);
        lab{end+1} = 'Esclusi dal fit';
    end
    h(end+1) = plot(real(Zfit)*1e-3, -imag(Zfit)*1e-3, 'c-', 'LineWidth', lw);  lab{end+1} = 'Fit';
    xlabel('Re(Z) (kOhm)')
    ylabel('-Im(Z) (kOhm)')
    title(['Cole-Cole Diagram - ' nome], 'Interpreter', 'none')
    legend(h, lab, 'Location', 'best')
    axis equal
end
