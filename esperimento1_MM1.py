"""
Esperimento 1 - Validazione del simulatore sulla coda M/M/1.

La M/M/1 e' l'unico modello di cui conosciamo tutto in forma chiusa:
    P(W=0) = 1 - rho,   E[W] = rho/(mu - lambda),   F_W(x) = 1 - rho e^{-(mu-lambda)x}.
Se la simulazione riproduce questi valori, il simulatore e' corretto e lo si puo'
usare con fiducia sugli altri modelli.

Produce:
  - a schermo: tabella simulato (con intervallo di confidenza al 95%) vs teorico;
  - fig_warmup.png      : E[W_n] stimato su molte repliche, per scegliere n0 (paragrafo 3.2);
  - fig_correlazione.png: media mobile su una sola simulazione (correlazione, paragrafo 3.3);
  - fig_empirica.png    : F_W empirica sovrapposta alla F_W teorica (paragrafo 3.4);
  - fig_istogramma.png  : istogramma dei tempi di attesa (paragrafo 3.4).
"""

import numpy as np
import matplotlib.pyplot as plt
import lindley as L

# ----------------------------- parametri ---------------------------------
lam, mu = 0.8, 1.0          # tasso di arrivo e di servizio -> rho = 0,8
N       = 1_000_000         # numero di clienti simulati
n0      = 20_000            # periodo di riscaldamento: ampio margine rispetto a fig_warmup
K       = 20                # numero di blocchi per l'intervallo di confidenza
seme    = 12345             # seme del generatore: rende i risultati riproducibili

rng = np.random.default_rng(seme)
rho = lam / mu

# ----------------------------- simulazione --------------------------------
Adist = L.Distribuzione("M", 1 / lam)   # intertempi esponenziali, media 1/lambda
Bdist = L.Distribuzione("M", 1 / mu)    # servizi esponenziali,    media 1/mu
A = Adist.genera(N, rng)
B = Bdist.genera(N, rng)
W = L.simula_lindley_veloce(A, B)

# controllo: le due versioni del simulatore danno lo stesso risultato
W_ciclo = L.simula_lindley(A[:50_000], B[:50_000])
assert np.allclose(W_ciclo, W[:50_000]), "le due versioni del simulatore differiscono!"

Wr = W[n0:]                              # dati dopo il warm-up

# ----------------------------- stime --------------------------------------
EW_sim, EW_err = L.intervallo_confidenza_blocchi(Wr, K)
P0_sim, P0_err = L.intervallo_confidenza_blocchi((Wr == 0).astype(float), K)
P0_teo, EW_teo, F_teo = L.MM1(lam, mu)

print(f"M/M/1 con lambda = {lam}, mu = {mu}, rho = {rho}")
print(f"N = {N} clienti, warm-up n0 = {n0}, K = {K} blocchi\n")
print(f"{'Grandezza':<10}{'Simulato (IC 95%)':<28}{'Teorico':<10}{'Dentro IC?'}")
for nome, v, e, t in [("E[W]", EW_sim, EW_err, EW_teo), ("P(W=0)", P0_sim, P0_err, P0_teo)]:
    dentro = "si" if abs(v - t) <= e else "NO"
    print(f"{nome:<10}{v:.4f} +- {e:.4f}{'':<12}{t:<10.4f}{dentro}")

# ----------------------------- figure -------------------------------------
# 1) fase transitoria: media di W_n su R repliche indipendenti, tutte partite da W_1 = 0.
#    Mediando su tante repliche si elimina la casualita' e resta solo l'andamento
#    "medio" E[W_n], che parte da 0 e sale verso E[W] (paragrafo 3.2).
R, n_max = 2000, 3000
A_r = Adist.genera(R * n_max, rng).reshape(R, n_max)
B_r = Bdist.genera(R * n_max, rng).reshape(R, n_max)
U_r = B_r[:, :-1] - A_r[:, :-1]
S_r = np.concatenate((np.zeros((R, 1)), np.cumsum(U_r, axis=1)), axis=1)
W_r = S_r - np.minimum.accumulate(S_r, axis=1)
plt.figure(figsize=(7, 3.5))
plt.plot(np.arange(1, n_max + 1), W_r.mean(axis=0), lw=1, label=r"media di $W_n$ su %d repliche" % R)
plt.axhline(EW_teo, color="k", ls="--", lw=1, label=r"$E[W]$ teorico")
plt.xlabel("cliente $n$"); plt.ylabel(r"$E[W_n]$ stimato")
plt.legend(loc="lower right"); plt.tight_layout(); plt.savefig("fig_warmup.png", dpi=200); plt.close()

# 1b) media mobile su una sola simulazione: mostra quanto i W_n consecutivi
#     sono correlati (paragrafo 3.3), motivo per cui servono le medie a blocchi.
mm = L.media_mobile(W[:200_000], 5_000)
plt.figure(figsize=(7, 3.5))
plt.plot(np.arange(len(mm)) + 5_000, mm, lw=1, label="media mobile (finestra 5000)")
plt.axhline(EW_teo, color="k", ls="--", lw=1, label=r"$E[W]$ teorico")
plt.xlabel("cliente $n$"); plt.ylabel("media mobile di $W_n$")
plt.legend(loc="upper right"); plt.tight_layout(); plt.savefig("fig_correlazione.png", dpi=200); plt.close()

# 2) funzione di distribuzione empirica vs teorica
x = np.linspace(0, 25, 500)
plt.figure(figsize=(7, 4))
plt.step(x, L.F_empirica(Wr, x), where="post", label=r"$\widehat{F}_W(x)$ simulata")
plt.plot(x, F_teo(x), "k--", lw=1, label=r"$F_W(x) = 1-\rho e^{-(\mu-\lambda)x}$")
plt.plot([0], [P0_sim], "o", color="C0")
plt.xlabel("$x$"); plt.ylabel("$F_W(x)$"); plt.ylim(0, 1.02)
plt.legend(loc="lower right"); plt.tight_layout()
plt.savefig("fig_empirica.png", dpi=200); plt.close()

# 3) istogramma: la prima barra contiene l'atomo in zero
plt.figure(figsize=(7, 4))
plt.hist(Wr, bins=100, range=(0, 25), density=True, alpha=0.7)
plt.xlabel("tempo di attesa $W$"); plt.ylabel("densità (frequenza relativa)")
plt.tight_layout(); plt.savefig("fig_istogramma.png", dpi=200); plt.close()

print("\nFigure salvate: fig_warmup.png, fig_correlazione.png, fig_empirica.png, fig_istogramma.png")
