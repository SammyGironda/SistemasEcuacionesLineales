# Sistema de Optimizacion de Trafico en Redes - Metodos Numericos

Aplicacion web interactiva en Streamlit para resolver sistemas lineales Ax = b con metodos numericos
en el contexto de optimizacion de trafico en redes.

## Requisitos
- Windows 10/11
- Python 3.10+ (recomendado 3.12)
- Acceso a PowerShell

## Instalacion (Windows)
1. Abre PowerShell.
2. Entra a la carpeta del proyecto:

```powershell
cd "D:\DOCUMENTOS\Desktop\UMSA\7th-Semester\Analisis numerico\Proyecto1\MetodosNumericos"
```

3. Crea y activa un entorno virtual:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

4. Instala dependencias:

```powershell
python -m pip install -U pip
python -m pip install "streamlit>=1.30" "starlette>=0.36" numpy pandas plotly
```

## Ejecutar la aplicacion
Desde la misma carpeta:

```powershell
python -m streamlit run "codigo/app.py"
```

Streamlit abrira el navegador en `http://localhost:8501`.

## Notas importantes
- No ejecutes con `python codigo/app.py`. Debe ser con `streamlit run`.
- Si aparece el error:
  `ImportError: cannot import name 'DEFAULT_EXCLUDED_CONTENT_TYPES'`,
  actualiza Streamlit y Starlette:

```powershell
python -m pip install -U "streamlit>=1.30" "starlette>=0.36"
```

## Estructura
- `codigo/app.py`: aplicacion Streamlit (todo en un solo archivo).
- `Informe/`: documentos del proyecto.
