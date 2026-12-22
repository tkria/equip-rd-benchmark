"""Access to the tracked scientific configuration and external-resource registry.

All scientific parameters live in ``configs/poc.yaml``; all external datasets
live in ``configs/resources.yaml``. Nothing in this package may hard-code a
threshold, field name, ancestry group or sample set.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

POC_CONFIG_RELPATH = Path("configs/poc.yaml")
RESOURCES_CONFIG_RELPATH = Path("configs/resources.yaml")


def repo_root(start: Path | None = None) -> Path:
    """Return the repository root, identified by the tracked project.yaml."""
    here = (start or Path(__file__).resolve()).resolve()
    for candidate in [here, *here.parents]:
        if (candidate / "project.yaml").is_file():
            return candidate
    raise FileNotFoundError(f"No project.yaml found above {here}")


def bcftools() -> str:
    """The bcftools executable: $BCFTOOLS, else bcftools on PATH, else the project's conda environment (equip-rd-tools).

    The analyses were run with bcftools/htslib 1.24 (environment.yml of the archive repository; `make env` checks the version).
    """
    import os
    import shutil

    return (os.environ.get("BCFTOOLS") or shutil.which("bcftools")
            or str(Path.home() / "miniforge3/envs/equip-rd-tools/bin/bcftools"))


def _load_yaml(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"{path} must contain a YAML mapping")
    return data


def load_poc_config(root: Path | None = None) -> dict[str, Any]:
    root = root or repo_root()
    return _load_yaml(root / POC_CONFIG_RELPATH)


@dataclass(frozen=True)
class Resource:
    """One entry of the external-resource registry."""

    spec: dict[str, Any]
    root: Path
    default_root: str
    interim_root: str

    @property
    def id(self) -> str:
        return str(self.spec["id"])

    @property
    def acquire(self) -> str:
        return str(self.spec["acquire"])

    def _base(self) -> Path:
        override = self.spec.get("root_override")
        base = override or self.default_root
        return self.root / base

    def local_path(self) -> Path | None:
        rel = self.spec.get("local_path")
        return self._base() / rel if rel else None

    def index_local_path(self) -> Path | None:
        rel = self.spec.get("index_local_path")
        return self._base() / rel if rel else None

    def index_dir(self) -> Path | None:
        rel = self.spec.get("index_local_dir")
        return self._base() / rel if rel else None

    def contig_url(self, contig: str) -> str:
        template = self.spec.get("url_template")
        if not template:
            raise KeyError(f"Resource {self.id} has no url_template")
        return template.format(contig=contig)

    def contig_index_url(self, contig: str) -> str:
        template = self.spec.get("index_url_template")
        if not template:
            raise KeyError(f"Resource {self.id} has no index_url_template")
        return template.format(contig=contig)

    def contigs(self) -> list[str]:
        return list(self.spec.get("contigs", []))


class ResourceRegistry:
    """The parsed ``configs/resources.yaml``."""

    def __init__(self, spec: dict[str, Any], root: Path):
        self.root = root
        self._default_root = str(spec.get("root", "data/raw"))
        self._interim_root = str(spec.get("interim_root", "data/interim"))
        self._by_id: dict[str, Resource] = {}
        for entry in spec.get("resources", []):
            resource = Resource(entry, root, self._default_root, self._interim_root)
            if resource.id in self._by_id:
                raise ValueError(f"Duplicate resource id: {resource.id}")
            self._by_id[resource.id] = resource

    def __getitem__(self, resource_id: str) -> Resource:
        try:
            return self._by_id[resource_id]
        except KeyError as exc:
            raise KeyError(f"Unknown resource id: {resource_id}") from exc

    def __contains__(self, resource_id: object) -> bool:
        return resource_id in self._by_id

    def __iter__(self):
        return iter(self._by_id.values())

    def with_acquire(self, *values: str) -> list[Resource]:
        return [r for r in self._by_id.values() if r.acquire in values]


def load_resources(root: Path | None = None) -> ResourceRegistry:
    root = root or repo_root()
    return ResourceRegistry(_load_yaml(root / RESOURCES_CONFIG_RELPATH), root)


# ---------------------------------------------------------------------------
# Iteration 3 helpers (equip-rd). Same source of truth: configs/poc.yaml.
# ---------------------------------------------------------------------------
ROOT = repo_root()
CONFIG_PATH = ROOT / POC_CONFIG_RELPATH


def load_config(path: str | None = None) -> dict[str, Any]:
    return _load_yaml(Path(path)) if path else load_poc_config(ROOT)


def iteration3(path: str | None = None) -> dict[str, Any]:
    """The iteration-3 block of the configuration."""
    return load_config(path)["iteration3"]


def iteration4(path: str | None = None) -> dict[str, Any]:
    """The iteration-4 block of the configuration (adds to iteration 3, never overrides it)."""
    return load_config(path)["iteration4"]


def iteration5(path: str | None = None) -> dict[str, Any]:
    """The iteration-5 block of the configuration (adds to iterations 3 and 4, never overrides them)."""
    return load_config(path)["iteration5"]
