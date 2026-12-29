"""Command line interface for romancodex.

Usage examples
--------------
romancodex --lang es fetch --program 1006 --detector WFI02 --filter F106 --level L2 --backend missions
romancodex inspect file.asdf --json
python -m romancodex --lang en cutout file.asdf --ra 80.14 --dec -69.41 --size-arcsec 40 --outdir out
romancodex cutout file.asdf --ra 80.14 --dec -69.41 --width-arcsec 60 --height-arcsec 30 --sip-degree auto --planes all --embed-gwcs --asdf --outdir out

The language option is accepted both before and after the subcommand. Errors
that romancodex understands are printed as a single localized line and return
exit code 2, without a traceback.
"""

from __future__ import annotations

import argparse
import codecs
import json
import sys
from typing import Any

from . import __version__
from .errors import RomancodexError

# Short UI strings for normal (non-error) CLI output.
UI = {
    "en": {
        "found": "Products found: {n} (backend: {backend})",
        "saved": "Wrote {path}",
        "cached": "cached",
        "downloaded": "downloaded",
        "residual": (
            "GWCS to FITS TAN-SIP residual (degree {deg}, {fit_region}): "
            "forward RMS {rms:.4f} mas (max {max:.4f}), "
            "inverse RMS {inv_rms:.4f} mas ({inv_px:.5f} px, max {inv_max:.4f} mas)"
        ),
        "native_gwcs": "Native sliced GWCS verified: RMS {rms:.6f} mas, max {max:.6f} mas",
        "clipped": "Note: the cutout was trimmed at image edge(s): {edges}",
        "integrity": "Integrity: {status} (size_match={size_match}, etag_md5_match={etag_match})",
    },
    "es": {
        "found": "Productos encontrados: {n} (backend: {backend})",
        "saved": "Escrito {path}",
        "cached": "en caché",
        "downloaded": "descargado",
        "residual": (
            "Residual GWCS a FITS TAN-SIP (grado {deg}, {fit_region}): "
            "directo RMS {rms:.4f} mas (máx {max:.4f}), "
            "inverso RMS {inv_rms:.4f} mas ({inv_px:.5f} px, máx {inv_max:.4f} mas)"
        ),
        "native_gwcs": "GWCS nativo recortado verificado: RMS {rms:.6f} mas, máx {max:.6f} mas",
        "clipped": "Nota: el recorte se recortó en borde(s) de la imagen: {edges}",
        "integrity": "Integridad: {status} (size_match={size_match}, etag_md5_match={etag_match})",
    },
}


def _ui(lang: str, key: str, **fields) -> str:
    """Return a localized UI string."""
    return UI[lang if lang in UI else "en"][key].format(**fields)


def _add_lang(parser: argparse.ArgumentParser, top: bool) -> None:
    """Add the language option.

    On subparsers the default is SUPPRESS, so a language given before the
    subcommand is not overwritten by the subparser default.
    """
    parser.add_argument(
        "--lang",
        choices=["es", "en"],
        default="en" if top else argparse.SUPPRESS,
        help="Output language / idioma de salida (es, en). Default: en.",
    )


def _add_region_args(parser: argparse.ArgumentParser, required_center: bool) -> None:
    """Add sky center, square/rectangular size, fitting, plane, and native GWCS options."""
    parser.add_argument("--ra", type=float, required=required_center, help="Center right ascension, ICRS degrees.")
    parser.add_argument("--dec", type=float, required=required_center, help="Center declination, ICRS degrees.")
    # Square or rectangular size options; validated together in _run_export / extract_cutout.
    parser.add_argument("--size-arcsec", type=float, default=None, help="Square cutout side in arcseconds.")
    parser.add_argument("--size-pix", type=float, default=None, help="Square cutout side in pixels.")
    parser.add_argument("--width-arcsec", type=float, default=None, help="Rectangular cutout width in arcseconds.")
    parser.add_argument("--height-arcsec", type=float, default=None, help="Rectangular cutout height in arcseconds.")
    parser.add_argument("--width-pix", type=float, default=None, help="Rectangular cutout width in pixels.")
    parser.add_argument("--height-pix", type=float, default=None, help="Rectangular cutout height in pixels.")
    parser.add_argument("--outdir", default="romancodex_out", help="Output directory.")

    # Wider range of WCS fitting options (v0.2).
    parser.add_argument(
        "--sip-degree",
        default="3",
        help="SIP polynomial degree: 0..5 or 'auto' (default 3).",
    )
    parser.add_argument(
        "--target-rms-mas",
        type=float,
        default=1.0,
        help="Target forward RMS in mas when --sip-degree auto is used (default 1.0).",
    )
    parser.add_argument(
        "--fit-grid",
        type=int,
        default=30,
        help="Number of fit grid points per axis (default 30).",
    )
    parser.add_argument(
        "--eval-grid",
        type=int,
        default=61,
        help="Number of independent validation grid points per axis (default 61).",
    )
    parser.add_argument(
        "--eval-offset",
        type=float,
        default=0.5,
        help="Fractional spacing shift for the validation grid in [0, 1) (default 0.5).",
    )
    parser.add_argument(
        "--fit-region",
        choices=["region", "full"],
        default="region",
        help="Fit SIP over the exported 'region' (default) or the 'full' detector.",
    )
    parser.add_argument(
        "--rms-threshold-mas",
        type=float,
        default=50.0,
        help="Forward RMS threshold in mas for the GWCS to FITS residual (default 50).",
    )
    parser.add_argument(
        "--inv-rms-threshold-mas",
        type=float,
        default=None,
        help="Optional inverse (sky-to-pixel) RMS threshold in mas.",
    )
    parser.add_argument(
        "--on-exceed",
        choices=["warn", "error"],
        default="warn",
        help="Warn or fail when a residual RMS exceeds its threshold (default warn).",
    )

    # Extra planes & native GWCS preservation (v0.2).
    parser.add_argument(
        "--planes",
        default="sci,err,dq",
        help="Planes to preserve: 'sci,err,dq' (default), 'all', or comma-separated names.",
    )
    parser.add_argument(
        "--embed-gwcs",
        action="store_true",
        help="Embed the sliced native GWCS ASDF tree in a FITS 'GWCS' extension.",
    )
    parser.add_argument(
        "--asdf",
        dest="write_asdf",
        action="store_true",
        help="Also write a native ASDF cutout preserving the sliced GWCS and selected planes.",
    )

    parser.add_argument("--stretch", choices=["zscale", "arcsinh"], default="zscale", help="Quicklook stretch.")
    parser.add_argument("--prefix", default=None, help="Base name for output files.")


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser with the four subcommands."""
    parser = argparse.ArgumentParser(
        prog="romancodex",
        description="Utilities for real Nancy Grace Roman Space Telescope WFI ASDF products from MAST.",
    )
    parser.add_argument("--version", action="version", version=f"romancodex {__version__}")
    _add_lang(parser, top=True)
    sub = parser.add_subparsers(dest="command", required=True)

    p_fetch = sub.add_parser("fetch", help="Search and download public Roman WFI ASDF products from MAST.")
    _add_lang(p_fetch, top=False)
    p_fetch.add_argument("--program", default=None, help="Roman program identifier, e.g. 1006.")
    p_fetch.add_argument("--detector", default=None, help="WFI detector, WFI01 to WFI18.")
    p_fetch.add_argument("--filter", dest="optical_element", default=None, help="Optical element, e.g. F106.")
    p_fetch.add_argument("--level", default=None, help="Calibration level, L2 or L3.")
    p_fetch.add_argument("--limit", type=int, default=10, help="Maximum number of products (default 10).")
    p_fetch.add_argument("--filename", default=None, help="Keep only this exact product file name.")
    p_fetch.add_argument(
        "--backend",
        choices=["missions", "observations"],
        default="missions",
        help="MAST query backend: 'missions' (default, MastMissions with fallback) or 'observations'.",
    )
    p_fetch.add_argument("--download", action="store_true", help="Download the matching products.")
    p_fetch.add_argument(
        "--verify-remote-headers",
        action="store_true",
        help="Issue a HEAD request for cached files to compare size and ETag against MAST.",
    )
    p_fetch.add_argument("--cache-dir", default="mast_cache", help="Local download cache directory.")
    p_fetch.add_argument("--json", action="store_true", help="Print JSON.")

    p_inspect = sub.add_parser("inspect", help="Summarize a local Roman WFI ASDF file.")
    _add_lang(p_inspect, top=False)
    p_inspect.add_argument("file", help="Path to the ASDF file.")
    p_inspect.add_argument("--json", action="store_true", help="Print JSON.")
    p_inspect.add_argument("--no-sha256", action="store_true", help="Skip the SHA256 computation.")

    p_cut = sub.add_parser("cutout", help="Export a calibrated cutout around (RA, Dec).")
    _add_lang(p_cut, top=False)
    p_cut.add_argument("file", help="Path to the ASDF file.")
    _add_region_args(p_cut, required_center=True)

    p_exp = sub.add_parser("export", help="Convert a full ASDF product, or a subregion, to FITS + PNG + JSON.")
    _add_lang(p_exp, top=False)
    p_exp.add_argument("file", help="Path to the ASDF file.")
    _add_region_args(p_exp, required_center=False)
    return parser


def _print_json(obj: Any) -> None:
    """Print an object as indented JSON, keeping non-ASCII characters readable."""
    print(json.dumps(obj, indent=2, ensure_ascii=False, default=str))


def _run_export(args, lang: str) -> int:
    """Shared implementation of the cutout and export subcommands."""
    from .errors import RomancodexError as _Err
    from .export import export_product

    has_any_size = any(
        v is not None
        for v in (
            args.size_arcsec,
            args.size_pix,
            args.width_arcsec,
            args.height_arcsec,
            args.width_pix,
            args.height_pix,
        )
    )
    # A subregion needs the center and a size together. export allows none of
    # them (full image) but rejects a partial specification.
    given = [args.ra is not None, args.dec is not None, has_any_size]
    if any(given) and not all(given):
        raise _Err("partial_region")

    result = export_product(
        args.file,
        args.outdir,
        ra_deg=args.ra,
        dec_deg=args.dec,
        size_arcsec=args.size_arcsec,
        size_pix=args.size_pix,
        width_arcsec=args.width_arcsec,
        height_arcsec=args.height_arcsec,
        width_pix=args.width_pix,
        height_pix=args.height_pix,
        sip_degree=args.sip_degree,
        threshold_mas=args.rms_threshold_mas,
        inv_threshold_mas=args.inv_rms_threshold_mas,
        on_exceed=args.on_exceed,
        stretch=args.stretch,
        lang=lang,
        prefix=args.prefix,
        n_fit=args.fit_grid,
        n_eval=args.eval_grid,
        eval_offset=args.eval_offset,
        fit_region=args.fit_region,
        target_rms_mas=args.target_rms_mas,
        planes=args.planes,
        embed_gwcs=args.embed_gwcs,
        write_asdf=args.write_asdf,
    )
    for key in ("fits", "png", "asdf", "provenance"):
        if result.get(key):
            print(_ui(lang, "saved", path=result[key]))
    fit_dict = result["manifest"]["gwcs_to_fits"]
    print(
        _ui(
            lang,
            "residual",
            deg=fit_dict["sip_degree"],
            fit_region=fit_dict["fit_region"],
            rms=result["rms_mas"],
            max=result["max_mas"],
            inv_rms=result["inv_rms_mas"],
            inv_px=result["inv_rms_px"],
            inv_max=result["inv_max_mas"],
        )
    )
    native = result["manifest"].get("native_gwcs")
    if native:
        print(
            _ui(
                lang,
                "native_gwcs",
                rms=native["verify_rms_mas"],
                max=native["verify_max_mas"],
            )
        )
    region = result["manifest"]["region"]
    if region["clipped"]:
        print(_ui(lang, "clipped", edges=", ".join(region["clipped_edges"])))
    if result["warning"]:
        print(result["warning"], file=sys.stderr)
    return 0


def main(argv: list[str] | None = None) -> int:
    """Entry point. Returns a process exit code."""
    # Windows pipes and redirected files default to a legacy code page such as
    # cp1252, which garbles Spanish accents and cannot encode every character.
    # Switch streams to UTF-8 before parsing arguments so that help messages,
    # argument errors, results and localized errors all use the same encoding.
    for stream in (sys.stdout, sys.stderr):
        # Text captures (io.StringIO) lack reconfigure(), and a windowed
        # Windows process may have no stdout or stderr at all (None).
        reconfigure = getattr(stream, "reconfigure", None)
        if not callable(reconfigure):
            continue
        try:
            # On Linux and other non-Windows systems, leave streams that are
            # already UTF-8 untouched, preserving their default error handlers
            # (surrogateescape for stdout, backslashreplace for stderr).
            if sys.platform != "win32":
                try:
                    current = codecs.lookup(getattr(stream, "encoding", None) or "").name
                except LookupError:
                    # Unknown encoding: treat it as needing conversion to UTF-8.
                    current = None
                if current == "utf-8":
                    continue
            # Replace any unencodable character (for example a lone surrogate)
            # instead of aborting the command with UnicodeEncodeError.
            reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, OSError, ValueError):
            # A closed, detached or otherwise non-reconfigurable stream should
            # not prevent the requested command from running.
            continue

    parser = build_parser()
    args = parser.parse_args(argv)
    lang = getattr(args, "lang", "en")

    try:
        if args.command == "fetch":
            from .fetch import fetch

            products = fetch(
                program=args.program,
                detector=args.detector,
                optical_element=args.optical_element,
                level=args.level,
                limit=args.limit,
                download=args.download,
                cache_dir=args.cache_dir,
                filename=args.filename,
                backend=args.backend,
                verify_remote_headers=args.verify_remote_headers,
            )
            if not products:
                from .errors import translate

                print(translate("no_results", lang), file=sys.stderr)
                return 1
            if args.json:
                _print_json(products)
            else:
                backend_used = products[0].get("backend_used", args.backend)
                print(_ui(lang, "found", n=len(products), backend=backend_used))
                for p in products:
                    line = (
                        f"{p['filename']}  program={p['program']}  detector={p['detector']}  "
                        f"filter={p['optical_element']}  level={p['calibration_level']}  "
                        f"start_utc={p['observation_start_utc']}"
                    )
                    if "download" in p:
                        d = p["download"]
                        state = _ui(lang, "cached" if d["from_cache"] else "downloaded")
                        integ = d.get("integrity", {})
                        line += f"\n    {state}: {d['path']}\n    SHA256: {d['sha256']}"
                        line += "\n    " + _ui(
                            lang,
                            "integrity",
                            status=integ.get("status", "unknown"),
                            size_match=integ.get("size_match"),
                            etag_match=integ.get("http_etag_md5_match"),
                        )
                    print(line)
            return 0

        if args.command == "inspect":
            from .inspect_asdf import format_summary, inspect_file

            summary = inspect_file(args.file, compute_sha256=not args.no_sha256)
            if args.json:
                _print_json(summary)
            else:
                print(format_summary(summary, lang))
            return 0

        if args.command in ("cutout", "export"):
            return _run_export(args, lang)

        parser.error("unknown command")
        return 2
    except RomancodexError as exc:
        # Known failures: one clear line in the chosen language, exit code 2.
        print("Error: " + exc.localized(lang), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
