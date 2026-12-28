function y_pred = model_fun(params, freq, Z_HF2)
% MODEL_FUN  Impedenza predetta dal modello di Fricke (3 parametri) o di Cole-Cole (4).
%
%   y_pred = model_fun(params, freq, Z_HF2)
%
%   INPUT
%     params : [Rinf, R0, tau]          -> modello di Fricke
%              [Rinf, R0, tau, alpha]   -> modello di Cole-Cole
%              Rinf [Ohm]  resistenza ad alta frequenza
%              R0   [Ohm]  resistenza a bassa frequenza
%              tau  [s]    costante di tempo (picco di -Im(Z) a f = 1/(2*pi*tau))
%              alpha [-]   0 <= alpha < 1, "ribassamento" del semicerchio
%     freq   : vettore riga delle frequenze [Hz]
%     Z_HF2  : impedenza strumentale in serie (HF2LI + HF2TA = 50 + 50 Ohm)
%   OUTPUT
%     y_pred : [Re(Z), Im(Z)] concatenati in un unico vettore riga (lungo 2*N),
%              nello stesso formato del vettore dei dati y usato in obj_fun.
%
%   Z(w) = Rinf + (R0 - Rinf) / (1 + (j w tau)^(1 - alpha)) + Z_HF2
%   (con alpha = 0 si ritrova il modello di Fricke)
%
% Procedimento: leggo i parametri (alpha = 0 se sono 3, cioe' Fricke),
% calcolo Z(w) con la formula di Cole-Cole, aggiungo l'impedenza strumentale e
% restituisco parte reale e immaginaria concatenate.

Rinf = params(1);
R0   = params(2);
tau  = params(3);
if numel(params) == 4
    alpha = params(4);      % Cole-Cole
else
    alpha = 0;              % Fricke
end

omega   = 2*pi*freq;
Z_model = Rinf + (R0 - Rinf) ./ (1 + (1i*omega*tau).^(1 - alpha));
Z_total = Z_model + Z_HF2;

y_pred = [real(Z_total), imag(Z_total)];
end
