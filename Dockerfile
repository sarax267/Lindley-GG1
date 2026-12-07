# Container per eseguire gli esperimenti della parte pratica (ricorrenza di Lindley, G/G/1).
#
# Costruzione dell'immagine (dalla cartella che contiene questo file):
#     docker build -t lindley .
#
# Esecuzione di tutti gli esperimenti, con i risultati salvati nella cartella
# "risultati" del computer:
#     docker run --rm -v "$(pwd)/risultati:/app/risultati" lindley
#
# Esecuzione di un solo esperimento:
#     docker run --rm -v "$(pwd)/risultati:/app/risultati" lindley python /app/esperimento1_MM1.py

FROM python:3.13-slim

# grafici senza interfaccia grafica e output di Python mostrato subito
ENV MPLBACKEND=Agg \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPATH=/app

WORKDIR /app

# prima le librerie (questo passaggio viene rifatto solo se cambia requirements.txt)
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# poi il codice
COPY lindley.py scenario.py \
     esperimento1_MM1.py verifica_equazione_integrale.py \
     esperimento2_GG1_media.py esperimento3_GG1_dimensionamento.py \
     esegui_tutto.sh ./
RUN chmod +x esegui_tutto.sh

# gli script salvano figure e tabelle nella cartella di lavoro corrente
WORKDIR /app/risultati

CMD ["/app/esegui_tutto.sh"]
