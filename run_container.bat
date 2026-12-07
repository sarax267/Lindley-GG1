@echo off
REM Esegue gli esperimenti nel container Docker (Windows).
REM
REM Uso (dal Prompt dei comandi o con doppio clic):
REM     run_container.bat                 esegue tutti gli esperimenti
REM     run_container.bat esperimento1    esegue solo esperimento1_MM1.py
REM     run_container.bat esperimento2    esegue solo esperimento2_GG1_media.py
REM     run_container.bat esperimento3    esegue solo esperimento3_GG1_dimensionamento.py
REM     run_container.bat verifica        esegue solo verifica_equazione_integrale.py
REM     run_container.bat build           ricostruisce l'immagine (dopo aver modificato il codice)
REM
REM I risultati (figure, tabelle, file di testo) vengono salvati nella cartella "risultati".
setlocal

set IMMAGINE=lindley
REM cartella in cui si trova questo script, senza la barra finale
set CARTELLA=%~dp0
set CARTELLA=%CARTELLA:~0,-1%

if "%1"=="build" goto costruisci

REM la prima volta l'immagine non esiste ancora: la si costruisce
docker image inspect %IMMAGINE% >nul 2>&1
if errorlevel 1 call :build_immagine
if errorlevel 1 goto errore

if not exist "%CARTELLA%\risultati" mkdir "%CARTELLA%\risultati"

set COMANDO=/app/esegui_tutto.sh
if "%1"=="esperimento1" set COMANDO=python /app/esperimento1_MM1.py
if "%1"=="esperimento2" set COMANDO=python /app/esperimento2_GG1_media.py
if "%1"=="esperimento3" set COMANDO=python /app/esperimento3_GG1_dimensionamento.py
if "%1"=="verifica"     set COMANDO=python /app/verifica_equazione_integrale.py

docker run --rm -v "%CARTELLA%\risultati:/app/risultati" %IMMAGINE% %COMANDO%
if errorlevel 1 goto errore
echo Risultati salvati in: %CARTELLA%\risultati
goto fine

:costruisci
call :build_immagine
goto fine

:build_immagine
echo Costruzione dell'immagine %IMMAGINE%...
docker build -t %IMMAGINE% "%CARTELLA%"
exit /b %errorlevel%

:errore
echo Si e' verificato un errore.

:fine
pause
endlocal
