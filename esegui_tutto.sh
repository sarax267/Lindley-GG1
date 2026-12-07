#!/bin/sh
# Esegue tutti gli esperimenti nell'ordine consigliato e salva l'output di ciascuno
# in un file di testo nella cartella corrente (nel container: /app/risultati).
set -e

echo "== Esperimento 1: validazione del simulatore (M/M/1) =="
python /app/esperimento1_MM1.py | tee risultati_esperimento1.txt

echo "== Verifica dell'equazione integrale =="
python /app/verifica_equazione_integrale.py | tee risultati_verifica.txt

echo "== Esperimento 2: E[W] nella G/G/1 e Kingman =="
python /app/esperimento2_GG1_media.py | tee risultati_esperimento2.txt

echo "== Esperimento 3: P(W > d) e dimensionamento (circa 5 minuti) =="
python /app/esperimento3_GG1_dimensionamento.py | tee risultati_esperimento3.txt

echo "Fatto: figure (.png), tabelle (.csv) e risultati (.txt) sono nella cartella risultati."
