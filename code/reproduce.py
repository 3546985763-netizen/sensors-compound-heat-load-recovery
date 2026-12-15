"""Offline preparation, non-DSAR statistics, and manuscript exports."""

import argparse
import atexit
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
PREPARE = ("acquire_climate_baseline.py", "acquire_data.py", "build_events.py", "acquire_eia_aux.py")
STATISTICS = (
    "main_analysis.py",
    "robustness_validation.py",
    "causal_check.py",
    "deepening/mechanism_exploration.py",
    "deepening/mechanism_analysis.py",
    "deepening/mechanism_relief_fast.py",
    "deepening/mechanism_robustness.py",
    "deepening/auxiliary_mechanism.py",
)
PRESENT = ("presentation/prepare_data.py", "presentation/render_figures.py", "presentation/supplementary_figures.py", "presentation/tables.py")


def run(scripts, env, extra_args=()):
    for script in scripts:
        print(f"[{env['RECOVERY_ALIGNMENT']}] {script}", flush=True)
        subprocess.run([sys.executable, "-B", str(ROOT / "code" / script), *extra_args], cwd=ROOT, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("prepare", "statistics", "present", "all", "saved-dsar-figure"))
    parser.add_argument("--alignment", choices=("legacy", "utc", "both"), default="both")
    parser.add_argument("--download-missing", action="store_true", help="allow EIA and NASA downloads during preparation")
    args = parser.parse_args()
    if args.step == "present" and args.alignment == "utc":
        parser.error("The manuscript figures and tables use legacy alignment. UTC review results are CSV files.")
    cache = ROOT / ".cache"
    cache.mkdir(exist_ok=True)
    scratch = tempfile.TemporaryDirectory(dir=cache)
    atexit.register(scratch.cleanup)
    env = os.environ | {
        "PYTHONPATH": str(ROOT / "code"),
        "PYTHONDONTWRITEBYTECODE": "1",
        "PYTHONNOUSERSITE": "1",
        "MPLBACKEND": "Agg",
        "MPLCONFIGDIR": str(cache / "matplotlib"),
        "XDG_CACHE_HOME": str(cache),
        "TMPDIR": scratch.name,
        "TEMP": scratch.name,
        "TMP": scratch.name,
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "RECOVERY_DOWNLOAD_MISSING": str(int(args.download_missing)),
    }
    alignments = ("legacy", "utc") if args.alignment == "both" else (args.alignment,)
    if args.step in {"prepare", "all"}:
        run(PREPARE[:1], env | {"RECOVERY_ALIGNMENT": alignments[0]})
        for alignment in alignments:
            run(PREPARE[1:], env | {"RECOVERY_ALIGNMENT": alignment})
    if args.step in {"statistics", "all"}:
        for alignment in alignments:
            run(STATISTICS, env | {"RECOVERY_ALIGNMENT": alignment})
    if args.step in {"present", "all"} and "legacy" in alignments:
        run(PRESENT, env | {"RECOVERY_ALIGNMENT": "legacy"})
    if args.step == "saved-dsar-figure":
        run(("presentation/supplementary_figures.py",), env | {"RECOVERY_ALIGNMENT": "legacy"},
            ("--saved-dsar-figure",))


if __name__ == "__main__":
    main()
