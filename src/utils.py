from __future__ import annotations

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE_DIR = PROJECT_ROOT / ".cache" / "matplotlib"
MPL_CACHE_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE_DIR))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


def ensure_dirs(*paths: Path) -> None:
    for path in paths:
        path.mkdir(parents=True, exist_ok=True)


def save_fig(path: Path, dpi: int = 180) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close()


def require_package(import_name: str, install_hint: str) -> None:
    try:
        __import__(import_name)
    except ImportError as exc:
        message = str(exc)
        if f"No module named '{import_name}'" in message:
            raise ImportError(
                f"Missing required package '{import_name}'. Install with: {install_hint}"
            ) from exc
        raise ImportError(
            f"Package '{import_name}' is installed but failed to import because of a dependency issue: "
            f"{message}. Try updating the environment from environment.yml or install the missing dependency."
        ) from exc
