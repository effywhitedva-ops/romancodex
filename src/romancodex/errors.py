"""Exception types and bilingual (English/Spanish) user messages for romancodex.

Every error raised by the library carries a short message key and formatting
fields. The CLI translates that key into the language chosen with the language
option, so the same failure is reported clearly in English or in Spanish.
Library callers still get an English message through the string form of the
exception.
"""

from __future__ import annotations

# Message catalog. Keys are stable identifiers; values are templates formatted
# with str.format. Keep both languages in sync when adding a message.
MESSAGES: dict[str, dict[str, str]] = {
    "file_not_found": {
        "en": "File not found: {path}",
        "es": "Archivo no encontrado: {path}",
    },
    "not_roman_wfi": {
        "en": "The file is not a Roman WFI ASDF product: {path} ({reason})",
        "es": "El archivo no es un producto ASDF del WFI de Roman: {path} ({reason})",
    },
    "corrupt_file": {
        "en": "Could not read the ASDF file (corrupt or unreadable): {path} ({reason})",
        "es": "No se pudo leer el archivo ASDF (corrupto o ilegible): {path} ({reason})",
    },
    "missing_wcs": {
        "en": "The file has no GWCS astrometric solution in meta.wcs: {path}",
        "es": "El archivo no tiene solución astrométrica GWCS en meta.wcs: {path}",
    },
    "outside_footprint": {
        "en": (
            "The requested position RA={ra} deg, Dec={dec} deg falls outside the "
            "detector footprint (inverse GWCS gives pixel x={x}, y={y}; image shape is "
            "{ny} x {nx} pixels)."
        ),
        "es": (
            "La posición solicitada RA={ra} grados, Dec={dec} grados cae fuera del campo "
            "del detector (el GWCS inverso da el píxel x={x}, y={y}; la imagen mide "
            "{ny} x {nx} píxeles)."
        ),
    },
    "bad_coordinate": {
        "en": "Invalid sky coordinate: RA must be within [0, 360) and Dec within [-90, 90] degrees (got RA={ra}, Dec={dec}).",
        "es": "Coordenada celeste inválida: RA debe estar en [0, 360) y Dec en [-90, 90] grados (se recibió RA={ra}, Dec={dec}).",
    },
    "bad_size": {
        "en": "Invalid cutout size: {reason}",
        "es": "Tamaño de recorte inválido: {reason}",
    },
    "empty_cutout": {
        "en": "The requested cutout does not overlap the image.",
        "es": "El recorte solicitado no se superpone con la imagen.",
    },
    "residual_exceeded": {
        "en": (
            "GWCS to FITS TAN-SIP forward residual RMS {rms:.4f} mas exceeds the threshold "
            "{threshold:.4f} mas."
        ),
        "es": (
            "El residual directo RMS de GWCS a FITS TAN-SIP {rms:.4f} mas supera el umbral "
            "de {threshold:.4f} mas."
        ),
    },
    "residual_warning": {
        "en": (
            "WARNING: GWCS to FITS TAN-SIP forward residual RMS {rms:.4f} mas exceeds the "
            "threshold {threshold:.4f} mas. The FITS WCS is an approximation; check "
            "GWCS_RMS_MAS and GWCS_MAX_MAS before using it for astrometry."
        ),
        "es": (
            "ADVERTENCIA: el residual directo RMS de GWCS a FITS TAN-SIP {rms:.4f} mas supera el "
            "umbral de {threshold:.4f} mas. El WCS FITS es una aproximación; revisa "
            "GWCS_RMS_MAS y GWCS_MAX_MAS antes de usarlo para astrometría."
        ),
    },
    "inv_residual_exceeded": {
        "en": (
            "GWCS to FITS TAN-SIP inverse residual RMS {rms:.4f} mas exceeds the threshold "
            "{threshold:.4f} mas."
        ),
        "es": (
            "El residual inverso RMS de GWCS a FITS TAN-SIP {rms:.4f} mas supera el umbral "
            "de {threshold:.4f} mas."
        ),
    },
    "inv_residual_warning": {
        "en": (
            "WARNING: GWCS to FITS TAN-SIP inverse residual RMS {rms:.4f} mas exceeds the "
            "threshold {threshold:.4f} mas. Check GWCS_INV_RMS and GWCS_INV_MAX before "
            "using sky-to-pixel inversions."
        ),
        "es": (
            "ADVERTENCIA: el residual inverso RMS de GWCS a FITS TAN-SIP {rms:.4f} mas supera "
            "el umbral de {threshold:.4f} mas. Revisa GWCS_INV_RMS y GWCS_INV_MAX antes "
            "de usar inversiones de cielo a píxel."
        ),
    },
    "bad_level": {
        "en": "Unsupported calibration level {level!r}. Use L2 or L3.",
        "es": "Nivel de calibración no soportado {level!r}. Usa L2 o L3.",
    },
    "bad_detector": {
        "en": "Unsupported detector {detector!r}. Use WFI01 to WFI18.",
        "es": "Detector no soportado {detector!r}. Usa WFI01 a WFI18.",
    },
    "bad_backend": {
        "en": "Unsupported MAST backend {backend!r}. Use 'missions' or 'observations'.",
        "es": "Backend de MAST no soportado {backend!r}. Usa 'missions' u 'observations'.",
    },
    "bad_planes": {
        "en": "Unsupported plane name(s): {planes}. Valid names: {valid}.",
        "es": "Nombre(s) de plano no soportado(s): {planes}. Nombres válidos: {valid}.",
    },
    "bad_fit_option": {
        "en": "Invalid WCS fit option: {reason}",
        "es": "Opción de ajuste WCS inválida: {reason}",
    },
    "mast_error": {
        "en": "MAST query or download failed: {reason}",
        "es": "Falló la consulta o descarga en MAST: {reason}",
    },
    "checksum_mismatch": {
        "en": "Integrity check failed for {path}: {reason}",
        "es": "Falló la verificación de integridad para {path}: {reason}",
    },
    "no_results": {
        "en": "No public Roman WFI products matched the query.",
        "es": "Ningún producto público del WFI de Roman coincide con la consulta.",
    },
    # Raising this error means os.replace kept failing, typically on Windows
    # because another program holds the destination file open.
    "destination_in_use": {
        "en": (
            "Could not save the downloaded file: the destination file is in use by another program: {path}. "
            "Close the program using it and check write permissions, then try again ({reason})."
        ),
        "es": (
            "No se pudo guardar el archivo descargado: el archivo de destino está en uso por otro programa: {path}. "
            "Cierra el programa que lo usa y revisa los permisos de escritura; luego inténtalo de nuevo ({reason})."
        ),
    },
    "download_invalid": {
        "en": "Downloaded file is not an ASDF file: {path}",
        "es": "El archivo descargado no es un archivo ASDF: {path}",
    },
    "partial_region": {
        "en": (
            "A subregion export needs --ra, --dec and a size "
            "(--size-arcsec, --size-pix, --width-arcsec/--height-arcsec, or --width-pix/--height-pix)."
        ),
        "es": (
            "Una exportación de subregión necesita --ra, --dec y un tamaño "
            "(--size-arcsec, --size-pix, --width-arcsec/--height-arcsec o --width-pix/--height-pix)."
        ),
    },
}


def translate(key: str, lang: str = "en", **fields) -> str:
    """Return the message for a key in the requested language ("en" or "es").

    Unknown languages fall back to English so a bad language code never hides
    the underlying error.
    """
    lang = lang if lang in ("en", "es") else "en"
    template = MESSAGES[key][lang]
    return template.format(**fields)


class RomancodexError(Exception):
    """Base class for errors that the CLI reports without a traceback.

    Parameters
    ----------
    key:
        Key into the message catalog.
    fields:
        Values inserted into the message template.
    """

    def __init__(self, key: str, **fields):
        self.key = key
        self.fields = fields
        # English text is the default representation for library users.
        super().__init__(translate(key, "en", **fields))

    def localized(self, lang: str) -> str:
        """Return the error message in the requested language."""
        return translate(self.key, lang, **self.fields)


class NotRomanWFIError(RomancodexError):
    """Raised when a file is readable but is not a Roman WFI product."""


class CorruptFileError(RomancodexError):
    """Raised when a file cannot be parsed as ASDF."""


class OutsideFootprintError(RomancodexError):
    """Raised when the requested (RA, Dec) is outside the image footprint."""


class DestinationFileInUseError(RomancodexError):
    """Raised when a downloaded file cannot replace its cached destination.

    This separate class lets the network retry loop stop immediately, because
    downloading the product again would not release a local file lock.
    """


class ResidualThresholdError(RomancodexError):
    """Raised when the GWCS to FITS residual exceeds the threshold in error mode."""
