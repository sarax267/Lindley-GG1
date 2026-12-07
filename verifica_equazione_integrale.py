"""
Verifica della risoluzione numerica dell'equazione integrale (eq. iterazione).

Prima di usare il metodo sulla G/G/1, dove non esiste una soluzione esatta, lo si
controlla sui casi in cui la soluzione e' nota (servizi esponenziali):
    M/M/1 e G/M/1:  P(W > d) = sigma e^{-mu(1-sigma) d}   (con sigma = rho nella M/M/1).
"""

import numpy as np
import lindley as L
from scenario import modello, D_SCADENZA as d, MU

print(f"{'Modello':<9}{'rho':>5}{'P(W>d) numerica':>18}{'esatta':>12}{'errore %':>10}{'iterazioni':>12}")
for a in ["M", "D", "H2"]:
    for rho in [0.6, 0.8]:
        A, B = modello(a, "M", rho)
        x, F, it = L.equazione_integrale(A, B, h=0.02)
        num = L.P_supera(x, F, d)
        s = L.sigma_GM1(A, MU)
        esatta = s * np.exp(-MU * (1 - s) * d)
        print(f"{L.kendall(A, B):<9}{rho:>5}{num:>18.5f}{esatta:>12.5f}"
              f"{100 * (num - esatta) / esatta:>10.2f}{it:>12}")
