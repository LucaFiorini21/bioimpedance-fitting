# Fit di dati di bioimpedenza

Fit di spettri di bioimpedenza con i modelli di Fricke e Cole-Cole (MATLAB).

**Autore:** Luca Fiorini  
**Corso:** Modellazione e Simulazione di Sistemi Fisiologici (MSSF), A.A. 2025/2026, Ingegneria Medica, Università di Roma Tor Vergata

## Obiettivo

Ricavare l'impedenza dalle misure di uno spettroscopio HF2LI + HF2TA e stimare i parametri dei modelli di Fricke (circuiti noti) e di Cole-Cole (campione biologico).

## Risultati principali

- Fricke_large: residuo relativo 0.21 % ed errori sui componenti entro l'1.5 %.
- Fricke_small: residuo 0.73 %, ma errore dell'11.7 % su R1, perché le resistenze sono confrontabili con quella in serie dello strumento.
- Banana: il modello di Cole-Cole (α = 0.35) ha residuo del 5.8 %, contro il 50.6 % di quello di Fricke.

![Banana: Fricke e Cole-Cole a confronto](figures/banana_confronto_fricke_vs_cole_cole.png)

![Fricke_large: modello e misure](figures/fricke_large_fricke_z_f.png)

La descrizione completa è nella [relazione](docs/relazione.pdf).

## Come eseguire il codice

**Requisiti:** MATLAB (nessun toolbox).

Da MATLAB, partendo dalla cartella del repository:

```matlab
cd src
main_fit
```

Le figure vengono salvate in `src/figs/`.

## Struttura

| Percorso | Contenuto |
|---|---|
| `src/main_fit.m` | script principale |
| `src/model_fun.m` | modelli di Fricke e Cole-Cole |
| `src/obj_fun.m` | funzione obiettivo |
| `src/data/` | misure: `Banana.mat`, `Fricke_large.mat`, `Fricke_small.mat` |
| `figures/` | figure prodotte dal codice |
| `results/` | output dell'esecuzione |
| `docs/relazione.pdf` | relazione |

## Materiale del corso e di terzi

Non tutto il contenuto è opera dell'autore del repository:

- `obj_fun.m` e i dati in `data/`: forniti nel corso (prof.ssa F. Caselli, corso MSSF).
- `main_fit.m`: sviluppato a partire dal codice di lezione.

## Riferimenti

- K. S. Cole, R. H. Cole, *Dispersion and absorption in dielectrics*, J. Chem. Phys. 9 (1941) 341-351

## Licenza

Il codice dell'autore è distribuito con licenza [MIT](LICENSE). La licenza non si applica al materiale del corso e di terzi indicato sopra, che resta dei rispettivi autori.
