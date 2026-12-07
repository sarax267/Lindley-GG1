#!/bin/sh
# Esegue gli esperimenti nel container Docker (Linux / macOS).
#
# Uso:
#     ./run_container.sh                 esegue tutti gli esperimenti
#     ./run_container.sh esperimento1    esegue solo esperimento1_MM1.py
#     ./run_container.sh esperimento2    esegue solo esperimento2_GG1_media.py
#     ./run_container.sh esperimento3    esegue solo esperimento3_GG1_dimensionamento.py
#     ./run_container.sh verifica        esegue solo verifica_equazione_integrale.py
#     ./run_container.sh build           ricostruisce l'immagine (dopo aver modificato il codice)
#
# I risultati (figure, tabelle, file di testo) vengono salvati nella cartella "risultati".
set -e

IMMAGINE=lindley
# cartella in cui si trova questo script (funziona anche se lo si lancia da un'altra cartella)
CARTELLA="$(cd "$(dirname "$0")" && pwd)"

costruisci() {
    echo "Costruzione dell'immagine '$IMMAGINE'..."
    docker build -t "$IMMAGINE" "$CARTELLA"
}

if [ "$1" = "build" ]; then
    costruisci
    exit 0
fi

# la prima volta l'immagine non esiste ancora: la si costruisce
if ! docker image inspect "$IMMAGINE" >/dev/null 2>&1; then
    costruisci
fi

mkdir -p "$CARTELLA/risultati"

case "$1" in
    "")            COMANDO="/app/esegui_tutto.sh" ;;
    esperimento1)  COMANDO="python /app/esperimento1_MM1.py" ;;
    esperimento2)  COMANDO="python /app/esperimento2_GG1_media.py" ;;
    esperimento3)  COMANDO="python /app/esperimento3_GG1_dimensionamento.py" ;;
    verifica)      COMANDO="python /app/verifica_equazione_integrale.py" ;;
    *) echo "Opzione sconosciuta: $1"
       echo "Usa: ./run_container.sh [esperimento1|esperimento2|esperimento3|verifica|build]"
       exit 1 ;;
esac

docker run --rm -v "$CARTELLA/risultati:/app/risultati" "$IMMAGINE" $COMANDO
echo "Risultati salvati in: $CARTELLA/risultati"
