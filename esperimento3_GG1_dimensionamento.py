"""
Esperimento 3 - Requisito di latenza e dimensionamento del server edge (G/G/1).

Domanda progettuale dello scenario:
    qual e' il carico massimo rho_max per cui  P(W > d) <= eps,
    con d = 10 ms ed eps = 1% ?

Per rispondere non basta E[W]: serve la coda della funzione di distribuzione F_W.
Per la G/G/1 si usano tre strumenti dell'elaborato:
  1. equazione integrale di Lindley risolta numericamente (eq. iterazione)
     -> valore "esatto" a meno della discretizzazione;
  2. simulazione della ricorrenza (sezione 3) -> controllo indipendente, con IC;
  3. coda esponenziale di Kingman in traffico intenso (eq. heavytraffic)
     -> formula chiusa approssimata, utile per un dimensionamento rapido.

Parte A: P(W > d) in funzione di rho per quattro profili G/G/1.
Parte B: rho_max per tutte le 16 combinazioni di arrivi e servizi, con i due metodi
         (equazione integrale e Kingman), verificato con la simulazione.

Produce: fig_coda_PWd.png, fig_rho_max.png, tabella_dimensionamento.csv
"""

import csv
import numpy as np
import matplotlib.pyplot as plt
import lindley as L
from scenario import modello, ORDINE, D_SCADENZA as d, EPS, MU

H = 0.02                         # passo della griglia per l'equazione integrale (ms)
rng = np.random.default_rng(7)


def P_viol_integrale(a, b, rho):
    """P(W > d) dall'equazione integrale discretizzata."""
    A, B = modello(a, b, rho)
    x, F, _ = L.equazione_integrale(A, B, h=H)
    return L.P_supera(x, F, d)


def P_viol_sim(a, b, rho, N=2_000_000):
    """P(W > d) stimata con la simulazione: media a blocchi dell'indicatrice 1{W_n > d}."""
    A, B = modello(a, b, rho)
    W = L.simula(A, B, N, rng)[N // 20:]
    return L.intervallo_confidenza_blocchi((W > d).astype(float), K=20)


def P_viol_kingman(a, b, rho):
    A, B = modello(a, b, rho)
    return L.coda_kingman(A, B, d)


# ------------------------------------------------------------------
# PARTE A - coda P(W > d) in funzione del carico
# ------------------------------------------------------------------
CASI = [("E4", "E4"), ("E4", "H2"), ("H2", "E4"), ("H2", "H2")]
# intervallo di carico per ciascun caso: la zona interessante e' quella in cui
# P(W > d) attraversa eps (con traffico poco variabile serve un carico alto)
RANGE = {("E4", "E4"): (np.arange(0.60, 0.951, 0.01), [0.75, 0.8, 0.85, 0.9, 0.93]),
         ("E4", "H2"): (np.arange(0.10, 0.861, 0.02), [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]),
         ("H2", "E4"): (np.arange(0.25, 0.861, 0.02), [0.3, 0.4, 0.5, 0.6, 0.7, 0.8]),
         ("H2", "H2"): (np.arange(0.05, 0.861, 0.02), [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])}

fig, assi = plt.subplots(1, 4, figsize=(14, 3.8), sharey=True)
for ax, (a, b) in zip(assi, CASI):
    rho_lin, rho_sim = RANGE[(a, b)]
    rho_sim = np.array(rho_sim)
    integ = [P_viol_integrale(a, b, r) for r in rho_lin]
    king = [P_viol_kingman(a, b, r) for r in rho_lin]
    sim = [P_viol_sim(a, b, r, N=4_000_000) for r in rho_sim]
    ax.plot(rho_lin, integ, "-", label="equazione integrale")
    ax.plot(rho_lin, king, "--", label="coda di Kingman")
    ax.errorbar(rho_sim, [s[0] for s in sim], yerr=[s[1] for s in sim],
                fmt="o", ms=4, capsize=3, label="simulazione (IC 95%)")
    ax.axhline(EPS, color="k", lw=0.8, ls=":")
    ax.text(rho_lin[-1], EPS * 0.6, r"$\varepsilon$ = 1%", fontsize=8, ha="right", va="top")
    ax.set_yscale("log"); ax.set_ylim(1e-5, 1.2)
    ax.set_title(f"{a}/{b}/1"); ax.set_xlabel(r"carico $\rho$")
    print(f"Parte A: {a}/{b}/1 fatto")
assi[0].set_ylabel(rf"$P(W > {d:g}$ ms$)$")
assi[0].legend(fontsize=8, loc="upper left")
plt.tight_layout(); plt.savefig("fig_coda_PWd.png", dpi=200); plt.close()

# ------------------------------------------------------------------
# PARTE B - carico massimo ammissibile per ogni profilo
# ------------------------------------------------------------------
righe = []
for a in ORDINE:
    for b in ORDINE:
        A1, B1 = modello(a, b, 0.5)
        if a == "D" and b == "D":
            # D/D/1: nessuna attesa per ogni rho < 1
            righe.append(dict(modello="D/D/1", cA2=0.0, cB2=0.0, rho_max=1.0,
                              rho_max_kingman=1.0, P_sim=0.0, IC=0.0))
            continue
        # metodo 1: equazione integrale + bisezione su P(W>d) - eps
        r_int = L.bisezione(lambda r: P_viol_integrale(a, b, r) - EPS, 0.05, 0.99, tol=1e-4)
        # metodo 3: coda di Kingman + bisezione
        r_kin = L.bisezione(lambda r: P_viol_kingman(a, b, r) - EPS, 0.01, 0.999, tol=1e-6)
        # verifica con la simulazione al carico trovato
        p, ic = P_viol_sim(a, b, r_int, N=4_000_000)
        righe.append(dict(modello=f"{a}/{b}/1", cA2=A1.c2, cB2=B1.c2, rho_max=r_int,
                          rho_max_kingman=r_kin, P_sim=p, IC=ic))
        print(f"Parte B: {a}/{b}/1  rho_max = {r_int:.3f}  (Kingman {r_kin:.3f})  "
              f"P(W>d) simulata = {p:.4f} +- {ic:.4f}")

with open("tabella_dimensionamento.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=righe[0].keys())
    w.writeheader(); w.writerows(righe)

print(f"\n{'Modello':<9}{'cA2':>6}{'cB2':>6}{'rho_max':>9}{'task/s':>8}{'Kingman':>9}"
      f"{'diff %':>8}{'P(W>d) sim (IC 95%)':>24}")
for r in righe:
    diff = 100 * (r["rho_max_kingman"] - r["rho_max"]) / r["rho_max"]
    print(f"{r['modello']:<9}{r['cA2']:>6.2f}{r['cB2']:>6.2f}{r['rho_max']:>9.3f}"
          f"{1000*MU*r['rho_max']:>8.0f}{r['rho_max_kingman']:>9.3f}{diff:>8.1f}"
          f"{r['P_sim']:>14.4f} +- {r['IC']:.4f}")

# mappa di rho_max (equazione integrale) e errore del dimensionamento con Kingman
M_int = np.array([[next(r["rho_max"] for r in righe if r["modello"] == f"{a}/{b}/1")
                   for b in ORDINE] for a in ORDINE])
M_kin = np.array([[next(r["rho_max_kingman"] for r in righe if r["modello"] == f"{a}/{b}/1")
                   for b in ORDINE] for a in ORDINE])
M_err = 100 * (M_kin - M_int) / M_int
etich_b = [f"{b}\n$c_B^2$={c:g}" for b, c in zip(ORDINE, [0, .25, 1, 4])]
etich_a = [f"{a}\n$c_A^2$={c:g}" for a, c in zip(ORDINE, [0, .25, 1, 4])]
fig, assi = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(wspace=0.35))
im0 = assi[0].imshow(M_int, cmap="viridis", vmin=0, vmax=1)
im1 = assi[1].imshow(M_err, cmap="RdBu_r", vmin=-300, vmax=300)
for i in range(4):
    for j in range(4):
        assi[0].text(j, i, f"{M_int[i, j]:.2f}", ha="center", va="center",
                     color="white" if M_int[i, j] < 0.6 else "black", fontsize=10)
        assi[1].text(j, i, f"{M_err[i, j]:+.0f}%", ha="center", va="center",
                     color="white" if abs(M_err[i, j]) > 180 else "black", fontsize=10)
for ax in assi:
    ax.set_xticks(range(4)); ax.set_xticklabels(etich_b); ax.set_xlabel("servizi")
    ax.set_yticks(range(4)); ax.set_yticklabels(etich_a); ax.set_ylabel("arrivi")
assi[0].set_title(r"carico massimo $\rho_{max}$ (equazione integrale)")
assi[1].set_title(r"errore di $\rho_{max}$ con la coda di Kingman")
fig.colorbar(im0, ax=assi[0], shrink=0.8)
fig.colorbar(im1, ax=assi[1], shrink=0.8, label="rosso = sovrastima (non sicuro)")
plt.savefig("fig_rho_max.png", dpi=200, bbox_inches="tight"); plt.close()
print("\nSalvati: fig_coda_PWd.png, fig_rho_max.png, tabella_dimensionamento.csv")
