"""
scenario.py - Parametri dello scenario applicativo: server di edge computing.

Un server edge riceve richieste di elaborazione (task) da dispositivi vicini e le
elabora una alla volta, in ordine di arrivo (FIFO): e' una coda G/G/1.

Unita' di misura del tempo: millisecondi (ms).
  - tempo medio di elaborazione di un task:  E[B] = 1 ms  -> mu = 1 task/ms = 1000 task/s
  - carico rho = lambda E[B] = lambda (in task/ms)
  - requisito di latenza: al massimo il 100*eps % dei task puo' attendere in coda
    piu' di d ms, cioe'  P(W > d) <= eps.

Profili di traffico (stessa media, variabilita' diversa, Tabella 2):
  arrivi   (intertempi A):  D  periodico (sensori sincronizzati)        c_A^2 = 0
                            E4 quasi periodico (sensori con jitter)      c_A^2 = 1/4
                            M  molti utenti indipendenti (Poisson)       c_A^2 = 1
                            H2 traffico a raffica (video, eventi)        c_A^2 = 4
  servizi  (tempi B):       D  task identici (stesso modello di inferenza)  c_B^2 = 0
                            E4 task simili                                 c_B^2 = 1/4
                            M  task eterogenei                             c_B^2 = 1
                            H2 mix di task leggeri e pesanti               c_B^2 = 4
"""

from lindley import Distribuzione

EB  = 1.0      # ms, tempo medio di elaborazione
MU  = 1.0 / EB # task/ms
D_SCADENZA = 10.0   # ms, soglia di latenza d
EPS = 0.01          # probabilita' massima di superare la soglia
C2_H = 4.0          # c^2 dei profili a raffica / misti

# forme delle distribuzioni (la media viene fissata in base al carico)
FORME = {
    "D":  lambda m: Distribuzione("D", m),
    "E4": lambda m: Distribuzione("E", m, k=4),
    "M":  lambda m: Distribuzione("M", m),
    "H2": lambda m: Distribuzione("H", m, c2=C2_H),
}
ORDINE = ["D", "E4", "M", "H2"]          # dal meno al piu' variabile


def modello(arrivi, servizi, rho):
    """Restituisce (A, B) per il profilo scelto con carico rho (E[B] = 1 ms, E[A] = 1/rho)."""
    return FORME[arrivi](EB / rho), FORME[servizi](EB)
