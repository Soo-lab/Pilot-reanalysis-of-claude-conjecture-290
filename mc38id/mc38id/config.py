"""Paths, input discovery and genotyping thresholds for mc38id.

Layout: this file lives at <repo>/mc38id/mc38id/config.py.
  REPO_ROOT  = parents[2] of this file (the repository root).
  APP_ROOT   = parents[1] (the mc38id/ app directory, holds data/ and cache/).

Every path and threshold can be overridden by an environment variable.
Importing this module never raises. A bad MC38ID_* value is recorded in CONFIG_PROBLEMS,
the default is used in its place, and every entry point (CLI, API, calibrate) calls
require_valid() first, so a bad setting stops the run with a clear message instead of
producing a verdict under a threshold the user did not ask for.
check_inputs() never raises on a missing file.
"""

import math
import os
from pathlib import Path

PKG_DIR = Path(__file__).resolve().parent
APP_ROOT = Path(__file__).resolve().parents[1]
_DEFAULT_REPO_ROOT = Path(__file__).resolve().parents[2]

# Plain-English problems with MC38ID_* settings. Empty when every setting is valid.
CONFIG_PROBLEMS = []


class ConfigError(ValueError):
    """A MC38ID_* setting is the wrong type or outside its allowed range. The message names it."""


def config_problems():
    """A copy of the list of configuration problems (empty when all settings are valid)."""
    return list(CONFIG_PROBLEMS)


def require_valid():
    """Raise ConfigError when any MC38ID_* setting was rejected. Entry points call this first."""
    if CONFIG_PROBLEMS:
        raise ConfigError("; ".join(CONFIG_PROBLEMS))


def validate():
    """Alias of require_valid(): raise ConfigError if any MC38ID_* setting was rejected."""
    require_valid()


def _env_path(var, default):
    value = os.environ.get(var)
    return Path(value).expanduser().resolve() if value else Path(default).resolve()


def _env_int(var, default, minimum=None, maximum=None):
    raw = os.environ.get(var)
    if raw is None or raw.strip() == "":
        return default
    try:
        value = int(raw.strip())
    except ValueError:
        CONFIG_PROBLEMS.append(f"{var} must be a whole number, got {raw!r}")
        return default
    if minimum is not None and value < minimum:
        CONFIG_PROBLEMS.append(f"{var} must be at least {minimum}, got {value}")
        return default
    if maximum is not None and value > maximum:
        CONFIG_PROBLEMS.append(f"{var} must be at most {maximum}, got {value}")
        return default
    return value


def _env_fraction(var, default):
    """A number in (0, 1]: a VAF. Zero is refused because 'present at VAF 0' would call everything."""
    raw = os.environ.get(var)
    if raw is None or raw.strip() == "":
        return default
    try:
        value = float(raw.strip())
    except ValueError:
        CONFIG_PROBLEMS.append(f"{var} must be a number greater than 0 and at most 1, got {raw!r}")
        return default
    if not math.isfinite(value) or not (0.0 < value <= 1.0):
        CONFIG_PROBLEMS.append(f"{var} must be a number greater than 0 and at most 1, got {raw!r}")
        return default
    return value


# --- Paths -----------------------------------------------------------------
REPO_ROOT = _env_path("MC38ID_REPO_ROOT", _DEFAULT_REPO_ROOT)
RESULTS_DIR = REPO_ROOT / "results"
VARIANTS_VCF = _env_path("MC38ID_VCF", REPO_ROOT / "results" / "variants" / "somatic.vcf.gz")
SAMPLES_TSV = _env_path("MC38ID_SAMPLES", REPO_ROOT / "data" / "meta" / "samples.tsv")
REF_FASTA = _env_path("MC38ID_REF_FASTA", REPO_ROOT / "data" / "ref" / "GRCm39.fa")
WEB_DIR = PKG_DIR / "web"
APP_DATA_DIR = APP_ROOT / "data"
CACHE_DIR = _env_path("MC38ID_CACHE_DIR", APP_ROOT / "cache")

# Inputs checked by check_inputs(). ref_fasta is optional (only CRAM input needs it).
REQUIRED_INPUTS = ("variants_vcf", "samples_tsv")
OPTIONAL_INPUTS = ("ref_fasta",)


def ensure_cache_dir():
    """Create CACHE_DIR on demand and return it."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    return CACHE_DIR


def check_inputs():
    """Return {name: {path, exists, size, mtime}} for each input. Never raises.

    size is bytes (int) or None; mtime is a POSIX timestamp (float) or None.
    """
    inputs = {
        "variants_vcf": VARIANTS_VCF,
        "samples_tsv": SAMPLES_TSV,
        "ref_fasta": REF_FASTA,
    }
    report = {}
    for name, path in inputs.items():
        entry = {"path": str(path), "exists": False, "size": None, "mtime": None}
        try:
            if path.is_file():
                st = path.stat()
                entry.update(exists=True, size=st.st_size, mtime=st.st_mtime)
        except (OSError, ValueError):
            pass
        report[name] = entry
    return report


# --- Genotyping thresholds -------------------------------------------------
# Ranges: a depth below 1 would let zero reads count as "absent" (rule: never invent absence);
# a VAF outside (0, 1] is meaningless; a minimum alt count below 1 would call a site present on no reads.
# 20 matches the repo pipeline that defined these lineages (scripts/03_call_variants.sh,
# bcftools mpileup -q 20 -Q 20). At 20 this engine reproduces results/hotspots.tsv on all
# three Trp53 markers across all four validation CRAMs; at 13 three of those cells differ
# by 1-3 reads. A lineage checker must not disagree with the analysis that defined the
# lineages, so 20 is the default. Set MC38ID_MIN_BASEQ=13 for the looser bcftools default.
MIN_BASEQ = _env_int("MC38ID_MIN_BASEQ", 20, minimum=0, maximum=93)
MIN_MAPQ = _env_int("MC38ID_MIN_MAPQ", 20, minimum=0, maximum=255)
MIN_DEPTH = _env_int("MC38ID_MIN_DEPTH", 8, minimum=1)
MIN_ALT_READS = _env_int("MC38ID_MIN_ALT_READS", 3, minimum=1)
MIN_VAF = _env_fraction("MC38ID_MIN_VAF", 0.10)
SUBCLONAL_MIN_VAF = _env_fraction("MC38ID_SUBCLONAL_MIN_VAF", 0.05)


# --- Contig names ----------------------------------------------------------
def normalize_contig(name, available_contigs):
    """Map a user contig name onto one of available_contigs, or return None.

    Tries, in order: the name as-is, with 'chr' added, with 'chr' stripped.
    """
    if name is None:
        return None
    available = set(available_contigs)
    candidates = [name, "chr" + name]
    if name.startswith("chr"):
        candidates.append(name[3:])
    for candidate in candidates:
        if candidate in available:
            return candidate
    return None
