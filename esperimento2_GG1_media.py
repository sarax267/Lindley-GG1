"""
Esperimento 2 - Tempo medio di attesa nella G/G/1 e accuratezza di Kingman.

Per la G/G/1 non esiste una formula esatta di E[W] (paragrafo 2.3): si usano
l'approssimazione di Kingman (eq. kingman_approx) e il limite superiore
(eq. kingman_bound). Qui si confrontano con la simulazione, che fornisce il
valore di riferimento con il suo intervallo di confidenza.

Domande:
  1. quanto sbaglia l'approssimazione al variare del carico rho e della
     variabilita' di arrivi (c_A^2) e servizi (c_B^2)?
  2. il limite superiore e' sempre rispettato?

Produce: tabella_kingman.csv, fig_kingman_errore.png, fig_kingman_EW.png
"""

import csv
import numpy as np
import matplotlib.pyplot as plt
import lindley as L
from scenario import modello, ORDINE

RHO  = [0.5, 0.7, 0.8, 0.9, 0.95]
seme = 2026
rng  = np.random.default_rng(seme)

righe = []
for a in ORDINE:
    for b in ORDINE:
        for rho in RHO:
            A, B = modello(a, b, rho)
            approx, limite = L.kingman(A, B)
            # valore esatto, dove esiste (casi particolari della G/G/1):
            #   arrivi di Poisson  -> Pollaczek-Khinchine  lambda E[B^2] / (2(1-rho))
            #   servizi esponenziali -> G/M/1              sigma / (mu (1-sigma))
            if a == "M":
                esatto = (rho / B.m) * (B.var + B.m**2) / (2 * (1 - rho))
            elif b == "M":
                sg = L.sigma_GM1(A, 1.0 / B.m)
                esatto = sg / ((1.0 / B.m) * (1 - sg))
            else:
                esatto = float("nan")
            if a == "D" and b == "D":                 # D/D/1: nessuna attesa, banale
                righe.append(dict(modello=L.kendall(A, B), rho=rho, cA2=A.c2, cB2=B.c2,
                                  EW_sim=0.0, IC=0.0, esatto=0.0, approx=0.0, limite=0.0,
                                  err_rel=0.0, limite_ok=True))
                continue
            # piu' il carico e' alto, piu' lunga deve essere la simulazione (paragrafo 3.2)
            N = int(2e6 if rho <= 0.8 else (4e6 if rho <= 0.9 else 1e7))
            W = L.simula(A, B, N, rng)[N // 20:]       # scarta il 5% iniziale (warm-up)
            EW, ic = L.intervallo_confidenza_blocchi(W, K=20)
            righe.append(dict(modello=L.kendall(A, B), rho=rho, cA2=A.c2, cB2=B.c2,
                              EW_sim=EW, IC=ic, esatto=esatto, approx=approx, limite=limite,
                              err_rel=(approx - EW) / EW,
                              limite_ok=bool(EW - ic <= limite)))
        print("fatto:", a, "/", b)

with open("tabella_kingman.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=righe[0].keys())
    w.writeheader(); w.writerows(righe)

print(f"\n{'Modello':<10}{'rho':>5}{'E[W] sim (IC 95%)':>24}{'esatto':>9}{'Kingman':>10}{'err %':>8}{'limite':>10}{'ok':>4}")
for r in righe:
    print(f"{r['modello']:<10}{r['rho']:>5}{r['EW_sim']:>13.3f} +- {r['IC']:<7.3f}{r['esatto']:>9.3f}"
          f"{r['approx']:>10.3f}{100*r['err_rel']:>8.1f}{r['limite']:>10.3f}{'si' if r['limite_ok'] else 'NO':>4}")
ok_es = [abs(r["EW_sim"] - r["esatto"]) <= r["IC"] for r in righe if r["esatto"] == r["esatto"] and r["IC"] > 0]
print(f"\nValidazione: valore esatto dentro l'IC in {sum(ok_es)} casi su {len(ok_es)}")
print("\nLimite superiore sempre rispettato:", all(r["limite_ok"] for r in righe))

COLORI = {"D": "C0", "E4": "C1", "M": "C2", "H2": "C3"}   # un colore fisso per tipo di servizio

# ---- Figura 1: errore relativo dell'approssimazione in funzione di rho ----
fig, assi = plt.subplots(1, 4, figsize=(13, 3.6), sharey=True)
for ax, a in zip(assi, ORDINE):
    for b in ORDINE:
        if a == "D" and b == "D":
            continue
        rr = [r for r in righe if r["modello"].startswith(a + "/") and r["modello"].split("/")[1] == b]
        ax.plot([r["rho"] for r in rr], [100 * r["err_rel"] for r in rr], "o-", ms=4,
                color=COLORI[b], label=f"servizi {b} ($c_B^2$={rr[0]['cB2']:g})")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_ylim(-15, 160)
    # punti fuori scala: valore scritto accanto alla freccia
    for b in ORDINE:
        for r in righe:
            if r["modello"] == f"{a}/{b}/1" and 100 * r["err_rel"] > 160:
                ax.annotate(f"{100*r['err_rel']:.0f}%", xy=(r["rho"], 158), xytext=(r["rho"] + 0.05, 140),
                            fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_title(f"arrivi {a} ($c_A^2$={modello(a, 'M', 0.5)[0].c2:g})")
    ax.set_xlabel(r"carico $\rho$")
assi[0].set_ylabel("errore relativo di Kingman (%)")
assi[-1].legend(fontsize=8)
plt.tight_layout(); plt.savefig("fig_kingman_errore.png", dpi=200); plt.close()

# ---- Figura 2: E[W] simulato, approssimazione e limite per un caso G/G/1 tipico ----
for (a, b) in [("H2", "E4")]:
    rr = [r for r in righe if r["modello"] == f"{a}/{b}/1"]
    rho = np.array([r["rho"] for r in rr])
    plt.figure(figsize=(6.5, 4))
    plt.errorbar(rho, [r["EW_sim"] for r in rr], yerr=[r["IC"] for r in rr],
                 fmt="o", capsize=3, label="simulazione (IC 95%)")
    rho_f = np.linspace(0.45, 0.96, 200)
    ap = [L.kingman(*modello(a, b, x))[0] for x in rho_f]
    li = [L.kingman(*modello(a, b, x))[1] for x in rho_f]
    plt.plot(rho_f, ap, "-", label="approssimazione di Kingman")
    plt.plot(rho_f, li, "--", label="limite superiore di Kingman")
    plt.yscale("log")
    from matplotlib.ticker import ScalarFormatter
    plt.gca().yaxis.set_major_formatter(ScalarFormatter()); plt.gca().yaxis.set_minor_formatter(ScalarFormatter())
    plt.gca().tick_params(axis="y", which="minor", labelsize=7)
    plt.xlabel(r"carico $\rho$"); plt.ylabel(r"$E[W]$ (ms)")
    plt.title(f"{a}/{b}/1"); plt.legend(); plt.tight_layout()
    plt.savefig("fig_kingman_EW.png", dpi=200); plt.close()

print("Salvati: tabella_kingman.csv, fig_kingman_errore.png, fig_kingman_EW.png")
