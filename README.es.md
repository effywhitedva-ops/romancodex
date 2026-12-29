# romancodex

[English](README.md) | **Español**

Utilidades abiertas en Python y línea de comandos (licencia MIT) para trabajar con productos `.asdf` reales del Wide Field Instrument (WFI) del Nancy Grace Roman Space Telescope, descargados del archivo público MAST.

**Autora:** Effy Viridis (Independent Researcher, El Salvador, ORCID [0009-0004-5620-5352](https://orcid.org/0009-0004-5620-5352))

**Versión:** 0.2.0

**DOI:** [10.5281/zenodo.25769097](https://doi.org/10.5281/zenodo.25769097) (código y nota de software de cuatro páginas en Zenodo)

## Posicionamiento y qué hace

romancodex no se vende como una innovación desde cero. El ecosistema de software de Roman ya cuenta con piezas maduras: [roman_datamodels](https://roman-datamodels.readthedocs.io/en/latest/roman_datamodels/datamodels/general_structure.html) y [romancal](https://roman-pipeline.readthedocs.io/en/latest/) definen y calibran los archivos ASDF de Roman, [astroquery](https://docs.astropy.org/projects/astroquery/en/stable/mast/mast_missions.html) consulta MAST, [gwcs](https://gwcs.readthedocs.io/) evalúa y aproxima sistemas de coordenadas generalizados, y [astrocut](https://astrocut.readthedocs.io/en/latest/astrocut/index.html) de MAST ([tutorial de Roman](https://spacetelescope.github.io/roman_notebooks/notebooks/roman_cutouts/roman_cutouts.html)) ya realiza recortes ASDF y FITS de Roman, incluso en lotes y desde la nube.

Lo que romancodex aporta es un **abanico más amplio de ajustes astrométricos y trazabilidad auditable** en una sola herramienta de línea de comandos bilingüe (ES/EN) y biblioteca Python:

* **Astrometría directa e inversa auditada:** cada vez que el GWCS nativo se aproxima con un encabezado FITS TAN + SIP, romancodex mide tanto el residual directo (píxel a cielo) como el inverso (cielo a píxel) sobre una malla independiente y desplazada, los guarda en las cabeceras FITS y en el manifiesto JSON, y puede avisar o detenerse si se supera un umbral.
* **Ajustes configurables con compromisos explícitos:** grados SIP fijos (0 a 5) o modo `auto` (el menor grado que cumple un RMS objetivo), ajuste sobre la región recortada o sobre el detector completo, y control de las mallas de ajuste y validación.
* **Conservación opcional del GWCS nativo:** guarda el GWCS nativo recortado junto con la aproximación FITS, incrustado en una extensión FITS `GWCS` (`--embed-gwcs`) y/o en un archivo `.asdf` independiente (`--asdf`), verificado frente al GWCS original.
* **Copia sin pérdida de múltiples planos:** conserva `SCI`, `ERR`, `DQ` y planos adicionales de varianza, peso y contexto 3D de mosaicos (`--planes all`) sin remuestrear los píxeles.
* **Procedencia completa:** huellas SHA256 de la entrada y de cada salida, backend de consulta en MAST y estado de integridad, versiones de paquetes, parámetros de CLI y marca temporal UTC en un manifiesto JSON versionado (`0.2`).

## Comandos

* `fetch`: busca observaciones públicas del WFI de Roman en MAST y descarga productos científicos `.asdf` a una caché local. Usa `astroquery.mast.MastMissions(mission='roman_wfi')` por defecto (el servicio recomendado en la [guía de APIs de Roman en MAST](https://outerspace.stsci.edu/spaces/Roman/pages/473858402/APIs)), mantiene `Observations` con `--backend observations` y cae a `Observations` automáticamente si `MastMissions` no está disponible, registrando el backend usado. Los metadatos de MAST no publican una columna de checksum SHA256 o MD5 para productos WFI de Roman (se registra honestamente como `"not provided"`), por lo que `fetch` comprueba el tamaño descargado frente a MAST y `Content-Length`, compara cabeceras HTTP `ETag` de 32 caracteres hexadecimales contra el MD5 local, y calcula siempre el SHA256 local.
* `inspect`: lee un archivo local con `roman_datamodels`, comprueba que sea un producto del WFI de Roman y reporta programa, detector, elemento óptico, inicio y tiempo de exposición, nivel y versión de calibración, dimensiones, unidades de flujo, estadísticas robustas y conteo de cada bit DQ activo.
* `cutout`: extrae una región cuadrada (`--size-arcsec` o `--size-pix`) o rectangular (`--width-arcsec --height-arcsec` o `--width-pix --height-pix`) centrada en RA y Dec ICRS en grados. Si la ventana cruza un borde, se recorta y se registran los bordes afectados sin inventar relleno.
* `export`: escribe la imagen completa o una subregión como FITS + PNG + JSON (más `.asdf` opcional).

## Astrometría: opciones de ajuste, residuales y compromisos

Por defecto, romancodex ajusta una proyección TAN + SIP dentro de la región exportada (`--fit-region region`, `--sip-degree 3`, `--fit-grid 30`, `--eval-grid 61`, `--eval-offset 0.5`). Tanto el residual directo (`gwcs.pixel_to_world` frente a `fits_wcs.pixel_to_world`) como el inverso (`fits_wcs.world_to_pixel` frente a `gwcs.world_to_pixel`) se miden en la malla desplazada y se guardan en la cabecera `SCI` (`GWCS_RMS_MAS`, `GWCS_MAX_MAS`, `GWCS_MED_MAS`, `GWCS_INV_RMS`, `GWCS_INV_MAX`, `GWCS_INV_MED`, `GWCS_INV_RMS_PX`, `GWCS_INV_MAX_PX`, almacenados por astropy como tarjetas `HIERARCH`) y en el manifiesto JSON.

Compromisos observados sobre datos reales WFI02 F106 (L2) y F158 (L3):

* **`--fit-region region` frente a `full`:** ajustar dentro del recorte da residuales mucho menores que recortar un ajuste SIP del detector completo (por ejemplo, 0.03 mas frente a 10.14 mas de RMS directo en una esquina donde la distorsión es más fuerte). Usa `full` solo si necesitas que varios recortes compartan el mismo polinomio global.
* **`--sip-degree auto`:** prueba los grados 0 a 4 en orden ascendente y elige el menor grado que cumple `--target-rms-mas` (1.0 mas por defecto). En mosaicos L3 elige grado 0 (TAN lineal puro, 0.031 mas RMS); en recortes centrales L2 elige grado 2 (0.064 mas RMS). El grado 5 queda fuera de `auto` porque puede volverse inestable en detectores completos de 4088 x 4088, aunque puede pedirse de forma explícita.
* **Umbrales directo e inverso:** usa `--rms-threshold-mas` (50 mas por defecto) y opcionalmente `--inv-rms-threshold-mas` con `--on-exceed warn` o `error`. En esquinas L2 el residual inverso puede superar al directo (0.12 mas frente a 0.03 mas), por lo que conviene auditar ambos.
* **GWCS nativo exacto:** añade `--embed-gwcs` para incrustar el árbol ASDF del GWCS nativo recortado en una extensión FITS `GWCS` (legible con `romancodex.export.read_embedded_gwcs(ruta)`) y/o `--asdf` para escribir un recorte `.asdf` nativo. Ambos se verifican frente al GWCS original (residual ~0 mas).

Dentro de la biblioteca las coordenadas de píxel son 0-based. Los valores `CRPIX` del FITS siguen siendo 1-based, según el estándar FITS.

## Estructura del FITS y planos

Elige los planos con `--planes` (`sci,err,dq` por defecto, `all`, o una lista separada por comas).

| Extensión | Contenido |
| --- | --- |
| `PRIMARY` | Procedencia: archivo y SHA256 de entrada, programa, detector, filtro, límites, resumen de residuales directo e inverso, grado SIP, región de ajuste |
| `SCI` | Píxeles de ciencia copiados del ASDF, WCS FITS, `BUNIT`, palabras clave de residual directo e inverso |
| `ERR` | Arreglo de incertidumbre (float32, promoción sin pérdida desde float16 en L2), si se solicita y existe |
| `DQ` | Máscara de calidad de datos, uint32 idéntico bit a bit, si se solicita y existe |
| `VAR_POISSON`, `VAR_RNOISE`, `VAR_FLAT` | Planos de varianza (`--planes all` o explícito), float32, si existen |
| `WEIGHT`, `CONTEXT` | Peso de mosaico L3 (float32) y máscara de contexto 3D (uint32, idéntica bit a bit), si se solicitan y existen |
| `GWCS` | Opcional (`--embed-gwcs`): tabla binaria con el árbol ASDF serializado del GWCS nativo recortado |

Las imágenes calibradas de nivel 2 están en DN/s y los mosaicos de nivel 3 en MJy/sr. La unidad se deduce de los pasos del pipeline y se escribe en `BUNIT`.

## Instalación

```bash
python -m venv venv
. venv/bin/activate
pip install -r requirements.txt
pip install -e .
```

### Windows

En PowerShell, crea y activa el entorno virtual de esta manera y luego instala el paquete con las dependencias de prueba:

```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1
$env:PYTHONUTF8 = "1"
pip install -r requirements.txt
pip install -e .[test]
```

* La CLI escribe en UTF-8 en Windows. Aun así, se recomienda definir `PYTHONUTF8=1` en cada sesión de PowerShell para consolas antiguas y otras herramientas de Python.
* Guarda el proyecto en una ruta corta, como `C:\work\romancodex`. Windows limita las rutas a 260 caracteres (MAX_PATH) a menos que se habilite la compatibilidad con rutas largas.
* Define `ROMANCODEX_DATA` con el directorio que contiene los archivos reales L2 de prueba (por defecto, `data_cache` dentro del proyecto). Define `ROMANCODEX_L3_DATA` con la ruta del archivo real del mosaico L3. Las pruebas que necesitan un archivo de datos ausente se omiten.

```powershell
$env:ROMANCODEX_DATA = "C:\work\romancodex\data_cache"
$env:ROMANCODEX_L3_DATA = "C:\work\data\mosaic_l3.asdf"
python -m pytest -v
```

Las pruebas se ejecutaron en Windows 11 con Python 3.14 usando datos reales de MAST, después de las correcciones de compatibilidad con Windows: 28 pasaron y 1 se omitió (la prueba L3, porque `ROMANCODEX_L3_DATA` no estaba definida). Aetherios, un agente de IA local, realizó esa prueba, incluidas comprobaciones reales de la salida UTF-8 con `PYTHONUTF8=0` y de un archivo de destino bloqueado durante la descarga.

`validation_v0.2/run_validation_v02.py` es un registro congelado de la validación en Linux y contiene rutas fijas de Linux. Está sellado en `validation_v0.2/SHA256SUMS.txt`, por lo que se conserva sin cambios y no está pensado para ejecutarse tal cual en Windows.

## Línea de comandos

Funcionan tanto `romancodex` como `python -m romancodex`. Usa `--lang es` o `--lang en` (por defecto `en`), antes o después del subcomando.

```bash
romancodex --lang es fetch --program 1006 --detector WFI02 --filter F106 --level L2 --backend missions --download --verify-remote-headers --cache-dir data_cache
romancodex inspect data_cache/r0100601001001003011_0001_wfi02_f106_cal.asdf --json --lang es
romancodex --lang es cutout data_cache/r0100601001001003011_0001_wfi02_f106_cal.asdf --ra 80.1376 --dec -69.4127 --width-arcsec 60 --height-arcsec 30 --sip-degree auto --planes all --embed-gwcs --asdf --outdir outputs
romancodex --lang es export data_cache/r0100601001001002001_0001_wfi13_f062_cal.asdf --outdir outputs
```

## Pruebas

```bash
python -m pytest -v
```

Las pruebas científicas usan archivos públicos reales L2 de MAST en `data_cache/` y el mosaico real L3 en caché cuando está disponible. Los archivos artificiales pequeños aparecen solo en las pruebas de manejo de errores y fallback, y están etiquetados como fixtures unitarios.

## Validación

`validation_v0.2/` contiene el reporte de validación de la v0.2, la salida completa de `pytest -v` (27 pruebas en verde), la tabla comparativa de residuales directos e inversos para distintos ajustes en L2 (centro y esquina) y L3, la comprobación en vivo de `MastMissions` e integridad, manifiestos v0.2 de ejemplo, vistas rápidas PNG y `SHA256SUMS.txt` verificado. El registro congelado de la v0.1 sigue intacto en `validation_v0.1/`.

## Colaboración con IA

Shoggothsito, un agente de IA en Grok Bot, actuó como auditor: revisó el diseño y la validación, implementó los cambios de v0.2 y redactó la nota de software bajo la dirección de la autora. Aetherios, un agente de IA local, implementó v0.1 y verificó las pruebas en Windows 11 con el modelo Mistral 5 Nano. La autora definió la dirección científica, tomó las decisiones de diseño y es responsable de cualquier publicación.

## Licencia

MIT. Ver `LICENSE`.

## Postura ética de la autora

Este proyecto se publica bajo licencia MIT para facilitar la ciencia abierta y el escrutinio independiente. Como postura ética personal, la autora expresa su desacuerdo con el uso de este código o documentación por parte de Anthropic / Claude, al rechazar modelos corporativos que centralizan qué conocimiento es aceptable o qué pueden construir las personas.
