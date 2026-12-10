"""Offline benchmark and industrial STL workpiece catalogue."""

from __future__ import annotations

from pathlib import Path
import os


SOURCE_REPOSITORY = "https://github.com/match-BiBaZu/bibazu_geometry_to_pose"
SOURCE_COMMIT = "02d3fbcfcdc86fcf09ddbe40f39e89a936130447"
BENCHMARK_WORKPIECES = frozenset({
    "Df1a", "Df2i", "Df4a", "Dk1i", "Dk2a", "Dk4i", "Dl1a", "Dl2i", "Dl4a",
    "Kf1i", "Kf2a", "Kf4i", "Kk1a", "Kk2i", "Kk4a", "Kl1i", "Kl2a", "Kl4i",
    "Qf1i", "Qf2a", "Qf4i", "Qk1a", "Qk2i", "Qk4a", "Ql1i", "Ql2a", "Ql4i",
    "Rf1a", "Rf2i", "Rf3a", "Rf4i", "Rk1a", "Rk2i", "Rk3a", "Rk4i",
    "Rl1a", "Rl2i", "Rl3a", "Rl4i",
})


def catalog_directory() -> Path:
    if root := os.environ.get("DASHAS_DROP_SIM_CATALOG_DIR"):
        return Path(root).expanduser().resolve()
    return Path(__file__).resolve().parent / "assets" / "catalog"


def catalog_models(*, benchmark_only: bool = False) -> dict[str, Path]:
    """Return STL files by name, optionally limiting bundled legacy exports.

    The paired-CAD exporter uses the original benchmark set. An explicit
    catalogue-directory override always retains its complete supplied model set.
    """
    directory = catalog_directory()
    paths = list(directory.iterdir())
    if os.environ.get("DASHAS_DROP_SIM_CATALOG_DIR"):
        paths.extend(directory.glob("*/*"))
    models = {}
    for path in sorted(paths, key=lambda item: item.stem.casefold()):
        if path.is_file() and path.suffix.lower() == ".stl":
            if path.stem in models:
                raise ValueError(f"Doppeltes Werkstück im Katalog: {path.stem}")
            models[path.stem] = path
    if benchmark_only and not os.environ.get("DASHAS_DROP_SIM_CATALOG_DIR"):
        return {name: path for name, path in models.items() if name in BENCHMARK_WORKPIECES}
    return models
