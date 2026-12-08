# Ricorrenza di Lindley: dimensionamento di un server di edge computing (coda G/G/1)

Codice della parte applicativa dell'elaborato *La ricorrenza di Lindley*
(Università degli Studi di Firenze, corso di Laurea Magistrale di Ingegneria Informatica, Big Data and Distributed Systems ).

Un server di edge computing riceve task dai dispositivi e li elabora uno alla volta,
in ordine di arrivo: è una coda **G/G/1**. Il codice risponde alla domanda progettuale

> qual è il carico massimo $\rho_{max}$ per cui al massimo l'1% dei task attende in coda
> più di 10 ms, cioè $P(W > 10\ \text{ms}) \le 0{,}01$?

per 16 combinazioni di traffico (arrivi e tempi di elaborazione D, E4, M, H2), usando
tre metodi indipendenti:

1. **simulazione** della ricorrenza di Lindley $W_{n+1} = \max\{0,\ W_n + B_n - A_n\}$,
   calcolata con la passeggiata aleatoria $W_{n+1} = S_n - \min\{S_0, \dots, S_n\}$;
2. **equazione integrale di Lindley** risolta numericamente (iterazione su una griglia);
3. **approssimazione di Kingman** (media, limite superiore, coda in traffico intenso).

## Contenuto

| File | Descrizione |
|---|---|
| `lindley.py` | modulo con tutti gli strumenti: distribuzioni, simulatore, stime statistiche, equazione integrale, formule teoriche |
| `scenario.py` | parametri dello scenario: $E[B] = 1$ ms, $d = 10$ ms, $\varepsilon = 1\%$, profili di traffico |
| `esperimento1_MM1.py` | validazione del simulatore sulla coda M/M/1 |
| `verifica_equazione_integrale.py` | validazione dell'equazione integrale sui casi con soluzione esatta |
| `esperimento2_GG1_media.py` | tempo medio di attesa nella G/G/1 e accuratezza di Kingman |
| `esperimento3_GG1_dimensionamento.py` | probabilità $P(W > d)$ e carico massimo $\rho_{max}$ |
| `risultati_elaborato/` | figure, tabelle e risultati riportati nell'elaborato |
| `Dockerfile`, `requirements.txt` | container con le versioni esatte delle librerie |
| `run_container.sh`, `run_container.bat` | avvio del container (Linux/macOS e Windows) |

## Esecuzione con Docker (consigliata)

Il container fissa la versione di Python e delle librerie: rieseguendo gli esperimenti
si ottengono esattamente i valori dell'elaborato.

```
# Linux / macOS
./run_container.sh                # tutti gli esperimenti (circa 5 minuti)
./run_container.sh esperimento1   # un solo esperimento (anche esperimento2, esperimento3, verifica)

# Windows
run_container.bat
run_container.bat esperimento1
```

La prima esecuzione costruisce l'immagine (serve la connessione a Internet).
I risultati vengono salvati nella cartella `risultati/`.

## Esecuzione senza Docker

Serve Python 3 con le librerie elencate in `requirements.txt`:

```
pip install -r requirements.txt
python esperimento1_MM1.py
python verifica_equazione_integrale.py
python esperimento2_GG1_media.py
python esperimento3_GG1_dimensionamento.py
```

I semi dei generatori di numeri casuali sono fissati, quindi i risultati sono riproducibili.

## Risultato principale

Il carico massimo che rispetta il requisito va dal 100% (traffico e task perfettamente
regolari, D/D/1) al 59% della M/M/1, fino al 10% quando sia gli arrivi sia i task sono
molto variabili (H2/H2/1). Con task molto variabili la formula di Kingman sovrastima il
carico ammissibile fino a più di 3,5 volte: per un requisito sulla coda della
distribuzione serve l'intera funzione di distribuzione del tempo di attesa, non solo la media.

![Carico massimo ammissibile](risultati_elaborato/fig_rho_max.png)
