function E = obj_fun(params, y, freq, Z_HF2)
% OBJ_FUN  Funzione obiettivo (minimi quadrati) minimizzata da fminsearch.
%
%   E = obj_fun(params, y, freq, Z_HF2)
%
%   params : parametri del modello (vedi model_fun)
%   y      : dati misurati [Re(Z), Im(Z)] (vettore riga lungo 2*N)
%   freq   : frequenze dei dati [Hz]
%   Z_HF2  : impedenza strumentale in serie [Ohm]
%   E      : 1/2 * somma dei quadrati dei residui (parte reale e immaginaria)
%
% Procedimento: calcolo la predizione del modello, i residui rispetto ai dati e
% meta' della somma dei quadrati.

y_pred = model_fun(params, freq, Z_HF2);   % predizione del modello
e      = y_pred - y;                       % residui
E      = 1/2*sum(e.^2);
end
