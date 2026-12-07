"""
lindley.py - Strumenti per studiare una coda G/G/1 con la ricorrenza di Lindley.

Contiene:
  1. le distribuzioni della Tabella 2 (generazione, funzione di distribuzione,
     trasformata di Laplace-Stieltjes), tutte parametrizzate con la media m;
  2. il simulatore della ricorrenza W_{n+1} = max{0, W_n + B_n - A_n};
  3. le stime statistiche della sezione 3 (warm-up, medie a blocchi,
     intervallo di confidenza, funzione di distribuzione empirica);
  4. la risoluzione numerica dell'equazione integrale di Lindley (eq. iterazione);
  5. le formule teoriche: casi esatti (M/M/1, G/M/1) e Kingman per la G/G/1.

Notazione come nell'elaborato:
  A = intertempi di arrivo, B = tempi di servizio, W = tempo di attesa in coda,
  U = B - A (incrementi), Z = numeri uniformi in (0,1).
"""

import numpy as np
from scipy import stats
from scipy.signal import fftconvolve


# ---------------------------------------------------------------------------
# 1. DISTRIBUZIONI (Tabella 2), tutte con media m
# ---------------------------------------------------------------------------

class Distribuzione:
    """
    Una distribuzione della Tabella 2 con media m.
      tipo = "M" (esponenziale), "D" (deterministica), "U" (uniforme in (0,2m)),
             "E" (Erlang di ordine k), "H" (iperesponenziale bilanciata con c2 > 1).
    Metodi: genera(n, rng), cdf(x), lst(s), con_media(m) e gli attributi
            m (media), c2 (coefficiente di variazione al quadrato), var, sigla.
    """

    def __init__(self, tipo, m, k=None, c2=None):
        self.tipo, self.m, self.k = tipo, float(m), k
        if tipo == "M":
            self.c2, self.sigla = 1.0, "M"
        elif tipo == "D":
            self.c2, self.sigla = 0.0, "D"
        elif tipo == "U":
            self.c2, self.sigla = 1.0 / 3.0, "U"
        elif tipo == "E":
            self.c2, self.sigla = 1.0 / k, f"E{k}"
        elif tipo == "H":
            if c2 <= 1:
                raise ValueError("L'iperesponenziale richiede c2 > 1")
            self.c2, self.sigla = float(c2), f"H2"
            # parametrizzazione bilanciata (eq. H2)
            self.p = 0.5 * (1.0 + np.sqrt((c2 - 1.0) / (c2 + 1.0)))
            self.l1 = 2.0 * self.p / self.m
            self.l2 = 2.0 * (1.0 - self.p) / self.m
        else:
            raise ValueError("tipo sconosciuto: " + tipo)
        self.var = self.c2 * self.m**2           # Var(X) = c^2 m^2

    def con_media(self, m):
        """Stessa forma (stesso c^2), media diversa: serve per variare il carico."""
        return Distribuzione(self.tipo, m, k=self.k,
                             c2=self.c2 if self.tipo == "H" else None)

    # --- generazione con il metodo dell'inversione (paragrafo 3.1) ---
    def genera(self, n, rng):
        m = self.m
        if self.tipo == "M":
            return -m * np.log(1.0 - rng.random(n))
        if self.tipo == "D":
            return np.full(n, m)
        if self.tipo == "U":
            return 2.0 * m * rng.random(n)
        if self.tipo == "E":
            Z = 1.0 - rng.random((n, self.k))
            return -(m / self.k) * np.log(Z).sum(axis=1)
        if self.tipo == "H":
            Z1, Z2 = rng.random(n), 1.0 - rng.random(n)
            lam = np.where(Z1 < self.p, self.l1, self.l2)
            return -np.log(Z2) / lam

    # --- funzione di distribuzione F(x) = P(X <= x) ---
    def cdf(self, x):
        x = np.asarray(x, dtype=float)
        m = self.m
        if self.tipo == "M":
            return np.where(x < 0, 0.0, 1.0 - np.exp(-np.maximum(x, 0) / m))
        if self.tipo == "D":
            return (x >= m).astype(float)
        if self.tipo == "U":
            return np.clip(x / (2.0 * m), 0.0, 1.0)
        if self.tipo == "E":
            return stats.gamma.cdf(x, a=self.k, scale=m / self.k)
        if self.tipo == "H":
            xp = np.maximum(x, 0)
            F = self.p * (1 - np.exp(-self.l1 * xp)) + (1 - self.p) * (1 - np.exp(-self.l2 * xp))
            return np.where(x < 0, 0.0, F)

    # --- trasformata di Laplace-Stieltjes alpha(s) = E[e^{-sX}] (Tabella 2) ---
    def lst(self, s):
        m = self.m
        if self.tipo == "M":
            return 1.0 / (1.0 + m * s)
        if self.tipo == "D":
            return np.exp(-m * s)
        if self.tipo == "U":
            return (1 - np.exp(-2 * m * s)) / (2 * m * s)
        if self.tipo == "E":
            return (self.k / (self.k + m * s))**self.k
        if self.tipo == "H":
            return self.p * self.l1 / (self.l1 + s) + (1 - self.p) * self.l2 / (self.l2 + s)

    # --- valore oltre il quale la probabilita' residua e' trascurabile ---
    def x_max(self, coda=1e-12):
        m = self.m
        if self.tipo == "M":
            return -m * np.log(coda)
        if self.tipo == "D":
            return m
        if self.tipo == "U":
            return 2.0 * m
        if self.tipo == "E":
            return stats.gamma.ppf(1 - coda, a=self.k, scale=m / self.k)
        if self.tipo == "H":
            return -np.log(coda) / min(self.l1, self.l2)

    def __repr__(self):
        return f"{self.sigla}(m={self.m:g}, c2={self.c2:g})"


def kendall(A, B):
    """Sigla di Kendall del modello, es. 'H2/E4/1'."""
    return f"{A.sigla}/{B.sigla}/1"


# ---------------------------------------------------------------------------
# 2. SIMULATORE DELLA RICORRENZA DI LINDLEY
# ---------------------------------------------------------------------------

def simula_lindley(A, B):
    """
    Versione "didattica", identica alla formula (1) dell'elaborato:
        W_1 = 0,   W_{n+1} = max{0, W_n + B_n - A_n}.
    A e B sono gli array degli intertempi e dei tempi di servizio.
    """
    N = len(A)
    W = np.zeros(N)
    for n in range(N - 1):
        W[n + 1] = max(0.0, W[n] + B[n] - A[n])
    return W


def simula_lindley_veloce(A, B):
    """
    Stessa ricorrenza, calcolata con la passeggiata aleatoria (paragrafo 2.2.2):
    con S_0 = 0 e S_n = U_1 + ... + U_n vale  W_{n+1} = S_n - min{S_0, ..., S_n}.
    Molto piu' veloce del ciclo for, stesso risultato.
    """
    U = B[:-1] - A[:-1]
    S = np.concatenate(([0.0], np.cumsum(U)))
    return S - np.minimum.accumulate(S)


def simula(Adist, Bdist, N, rng):
    """Genera N intertempi e N servizi e restituisce i tempi di attesa W_1..W_N."""
    return simula_lindley_veloce(Adist.genera(N, rng), Bdist.genera(N, rng))


# ---------------------------------------------------------------------------
# 3. STIME STATISTICHE (paragrafi 3.2, 3.3, 3.4)
# ---------------------------------------------------------------------------

def media_mobile(W, finestra):
    """Media mobile dei W_n su una finestra di 'finestra' clienti."""
    c = np.cumsum(np.insert(W, 0, 0.0))
    return (c[finestra:] - c[:-finestra]) / finestra


def intervallo_confidenza_blocchi(X, K=20, livello=0.95):
    """
    Medie a blocchi (batch means): K blocchi consecutivi; restituisce
    (media, semiampiezza) dell'intervallo  media +- t_{K-1,1-alpha/2} s/sqrt(K)  (eq. IC).
    X deve essere gia' privo del periodo di riscaldamento.
    """
    b = len(X) // K
    medie = X[:K * b].reshape(K, b).mean(axis=1)
    t = stats.t.ppf(0.5 + livello / 2.0, K - 1)
    return medie.mean(), t * medie.std(ddof=1) / np.sqrt(K)


def F_empirica(W, x):
    """Funzione di distribuzione empirica (eq. Fempirica) nei punti x."""
    Ws = np.sort(W)
    return np.searchsorted(Ws, x, side="right") / len(Ws)


# ---------------------------------------------------------------------------
# 4. RISOLUZIONE NUMERICA DELL'EQUAZIONE INTEGRALE DI LINDLEY
# ---------------------------------------------------------------------------

def pmf_su_griglia(dist, h):
    """
    Discretizza una distribuzione sulla griglia 0, h, 2h, ...:
    p_k = P(X arrotondato a k h) = F((k+1/2)h) - F((k-1/2)h).
    """
    if dist.tipo == "D":
        # valore fisso m: la massa si divide tra i due punti di griglia vicini
        # in modo da conservare esattamente la media
        k = int(np.floor(dist.m / h)); r = dist.m / h - k
        p = np.zeros(k + 2); p[k] = 1 - r; p[k + 1] = r
        return p
    K = int(np.ceil(dist.x_max() / h)) + 1
    bordi = (np.arange(K + 1) + 0.5) * h
    F = dist.cdf(bordi)
    p = np.diff(np.concatenate(([0.0], F)))
    p[-1] += 1.0 - p.sum()                  # la piccola massa residua va nell'ultima cella
    return np.clip(p, 0.0, None)


def equazione_integrale(Adist, Bdist, h=0.02, L=None, tol=1e-10, max_iter=200000, w0=None):
    """
    Risolve numericamente l'equazione integrale di Lindley con lo schema iterativo
        F^{(j+1)}(x) = int F^{(j)}(x - y) dF_U(y),  x >= 0,   F^{(0)}(x) = 1   (eq. iterazione)
    dopo aver discretizzato A e B sulla griglia di passo h.
    In termini di variabili: W^{(j+1)} = max{0, W^{(j)} + U}, cioe' la ricorrenza di
    Lindley applicata alle distribuzioni invece che ai singoli valori.

    Restituisce (x, F_W(x), numero di iterazioni). L e' l'estensione della griglia di W.
    """
    pA, pB = pmf_su_griglia(Adist, h), pmf_su_griglia(Bdist, h)
    pU = np.convolve(pB, pA[::-1])          # distribuzione di U = B - A
    KA = len(pA) - 1                         # l'indice KA di pU corrisponde a U = 0
    if L is None:
        rho = Bdist.m / Adist.m
        stima = (Adist.var + Bdist.var) / (2 * Adist.m * (1 - rho))   # Kingman
        L = max(60.0 * stima, 20 * Bdist.m)
    n = int(L / h) + 1
    w = np.zeros(n)
    if w0 is None:
        w[0] = 1.0                           # F^{(0)}: W = 0 con certezza
    else:
        w[:min(n, len(w0))] = w0[:n]
    for j in range(1, max_iter + 1):
        c = fftconvolve(w, pU)               # distribuzione di W + U
        nuovo = np.empty(n)
        nuovo[0] = c[:KA + 1].sum()          # max{0, .}: la massa negativa va in zero
        nuovo[1:] = c[KA + 1:KA + n]
        nuovo = np.clip(nuovo, 0.0, None)
        nuovo[-1] += max(0.0, 1.0 - nuovo.sum())   # massa oltre L: tenuta nell'ultima cella
        diff = np.max(np.abs(np.cumsum(nuovo) - np.cumsum(w)))
        w = nuovo
        if diff < tol:
            break
    x = np.arange(n) * h
    return x, np.cumsum(w), j


def P_supera(x, F, d):
    """P(W > d) a partire dalla funzione di distribuzione calcolata sulla griglia x."""
    return 1.0 - np.interp(d, x, F)


# ---------------------------------------------------------------------------
# 5. FORMULE TEORICHE
# ---------------------------------------------------------------------------

def MM1(lam, mu):
    """M/M/1: P(W=0), E[W] e funzione F_W(x)."""
    rho = lam / mu
    return 1 - rho, rho / (mu - lam), (lambda x: 1 - rho * np.exp(-(mu - lam) * x))


def sigma_GM1(Adist, mu, tol=1e-13, max_iter=1_000_000):
    """
    G/M/1: risolve sigma = alpha(mu(1 - sigma)) con l'iterazione
    sigma_{j+1} = g(sigma_j) a partire da sigma_0 = 0 (paragrafo 3.1).
    """
    s = 0.0
    for _ in range(max_iter):
        nuovo = Adist.lst(mu * (1 - s))
        if abs(nuovo - s) < tol:
            return nuovo
        s = nuovo
    raise RuntimeError("Iterazione per sigma non convergente")


def GM1(sigma, mu):
    """G/M/1: P(W=0) = 1-sigma, E[W] = sigma/(mu(1-sigma)), F_W(x) = 1 - sigma e^{-mu(1-sigma)x}."""
    return 1 - sigma, sigma / (mu * (1 - sigma)), \
        (lambda x: 1 - sigma * np.exp(-mu * (1 - sigma) * x))


def kingman(Adist, Bdist):
    """
    G/G/1: approssimazione (eq. kingman_approx) e limite superiore (eq. kingman_bound)
    del tempo medio di attesa.
    """
    lam, EB = 1.0 / Adist.m, Bdist.m
    rho = lam * EB
    approx = rho / (1 - rho) * (Adist.c2 + Bdist.c2) / 2 * EB
    limite = lam * (Adist.var + Bdist.var) / (2 * (1 - rho))
    return approx, limite


def coda_kingman(Adist, Bdist, d, media="approssimazione"):
    """
    Coda esponenziale in traffico intenso (eq. heavytraffic):  P(W > d) ~ exp(-d / E[W]).
    Per E[W] si puo' usare
      - media="approssimazione": eq. kingman_approx, rho/(1-rho) (cA^2+cB^2)/2 E[B]
      - media="limite":          eq. kingman_bound,  lambda (Var A + Var B) / (2(1-rho))
    Per rho -> 1 le due coincidono. A carico medio-basso il limite superiore e' molto
    largo (con E[B] fisso, Var A = cA^2 / lambda^2 cresce quando lambda diminuisce),
    quindi per dimensionare si usa l'approssimazione.
    """
    approx, limite = kingman(Adist, Bdist)
    EW = approx if media == "approssimazione" else limite
    if EW <= 0:
        return 0.0
    return np.exp(-d / EW)


def bisezione(f, a, b, tol=1e-6):
    """Trova lo zero di una funzione crescente f su [a, b] (f(a) < 0 < f(b))."""
    fa = f(a)
    while b - a > tol:
        c = 0.5 * (a + b)
        fc = f(c)
        if (fc < 0) == (fa < 0):
            a, fa = c, fc
        else:
            b = c
    return 0.5 * (a + b)
