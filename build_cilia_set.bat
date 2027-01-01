@echo off
setlocal
cd /d "%~dp0"
REM Builds genes\cilia_primary.txt (SCGSv2 intersect CiliaCarta). Nothing to edit: just run it.
REM It finds python, installs the small packages it needs, downloads what it can, finds the
REM supplement files in this folder by itself, picks the gene column itself, and prints a report.

set PY=
where python >nul 2>nul && set PY=python
if "%PY%"=="" if exist "%USERPROFILE%\Miniconda3\python.exe" set PY="%USERPROFILE%\Miniconda3\python.exe"
if "%PY%"=="" if exist "%USERPROFILE%\miniconda3\python.exe" set PY="%USERPROFILE%\miniconda3\python.exe"
if "%PY%"=="" where py >nul 2>nul && set PY=py
if "%PY%"=="" (echo Could not find python. Open an Anaconda/Miniconda prompt and run this file from there. & pause & exit /b 1)

echo Using %PY%
%PY% -m pip install --quiet pandas openpyxl pypdf
if not exist genes mkdir genes

if not exist hgnc_complete_set.txt curl.exe -L --fail -s -o hgnc_complete_set.txt https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
if not exist hgnc_complete_set.txt (echo HGNC download failed; check your internet connection. & pause & exit /b 1)

REM Try to fetch the two supplements. If a download is refused, the file is removed and you get manual instructions below.
if not exist mbc-32-br13-s001.pdf (
  curl.exe -L --fail -s -A "Mozilla/5.0" -o mbc-32-br13-s001.pdf https://pmc.ncbi.nlm.nih.gov/articles/instance/8694072/bin/mbc-32-br13-s001.pdf
  %PY% -c "import sys;sys.exit(0 if open('mbc-32-br13-s001.pdf','rb').read(5)==b'%%PDF-' else 1)" 2>nul || del mbc-32-br13-s001.pdf 2>nul
)
if not exist mbc-32-br13-s002.pdf (
  curl.exe -L --fail -s -A "Mozilla/5.0" -o mbc-32-br13-s002.pdf https://pmc.ncbi.nlm.nih.gov/articles/instance/8694072/bin/mbc-32-br13-s002.pdf
  %PY% -c "import sys;sys.exit(0 if open('mbc-32-br13-s002.pdf','rb').read(5)==b'%%PDF-' else 1)" 2>nul || del mbc-32-br13-s002.pdf 2>nul
)
dir /b *0216705* *ciliacarta* 2>nul | findstr /r "." >nul || (
  curl.exe -L --fail -s -A "Mozilla/5.0" -o journal.pone.0216705.s014.xlsx "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0216705.s014"
  %PY% -c "import sys;sys.exit(0 if open('journal.pone.0216705.s014.xlsx','rb').read(2)==b'PK' else 1)" 2>nul || del journal.pone.0216705.s014.xlsx 2>nul
)

%PY% make_cilia_set.py --auto --hgnc hgnc_complete_set.txt --out genes\cilia_primary.txt
if errorlevel 1 goto manual
echo.
echo Done. Paste everything printed above into the chat.
pause
exit /b 0

:manual
echo.
echo ------------------------------------------------------------------
echo The script could not find or read both supplements. Download whichever is missing
echo into THIS folder (%CD%), keeping the file name, then run this file again:
echo   SCGSv2 (686 genes): open https://pmc.ncbi.nlm.nih.gov/articles/PMC8694072 , scroll to Supplemental Material,
echo       download BOTH PDFs (mbc-32-br13-s001.pdf and mbc-32-br13-s002.pdf). The script picks the one with the gene table.
echo   CiliaCarta (956 genes): open https://pmc.ncbi.nlm.nih.gov/articles/PMC6522010 , scroll to Supporting information,
echo       download "S3 Table" (an Excel file). Keep "0216705" in its file name.
echo Then paste the messages printed above into the chat if it still fails.
echo ------------------------------------------------------------------
pause
exit /b 1
