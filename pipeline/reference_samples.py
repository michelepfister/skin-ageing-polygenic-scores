"""Identify and freeze the development scoring and frequency-reference samples."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

SampleID = tuple[str, str]


@dataclass(frozen=True)
class Sample:
    fid: str
    iid: str
    pat: str
    mat: str
    superpop: str
    population: str

    @property
    def id(self) -> SampleID:
        return self.fid, self.iid

    @property
    def founder(self) -> bool:
        return self.pat == self.mat == "0"


def _sample_rows(raw: bytes, source: Path, required: set[str]):
    lines = raw.decode("utf-8").splitlines()
    columns = lines[0].removeprefix("#").split() if lines else []
    if not required <= set(columns) or len(columns) != len(set(columns)):
        raise ValueError(f"{source}: expected unique column names including {sorted(required)}")
    seen = set()
    for line in lines[1:]:
        values = line.split()
        if len(values) != len(columns):
            raise ValueError(f"{source}: malformed sample row")
        row = dict(zip(columns, values))
        key = row.get("FID", "0"), row["IID"]
        if key in seen or key[1] == "0":
            raise ValueError(f"{source}: duplicate or invalid sample ID {key}")
        seen.add(key)
        yield key, row


def read_samples(raw: bytes, source: Path) -> dict[SampleID, Sample]:
    samples = {}
    for key, row in _sample_rows(raw, source, {"IID", "PAT", "MAT", "SuperPop"}):
        samples[key] = Sample(*key, row["PAT"], row["MAT"], row["SuperPop"], row.get("Population", ""))
    if not samples:
        raise ValueError(f"{source}: empty PSAM")
    return samples


def requested_samples(
    samples: dict[SampleID, Sample],
    scoring: tuple[Path, bytes] | None,
    reference: tuple[Path, bytes] | None,
) -> tuple[set[SampleID], set[SampleID]]:
    founders = {key for key, sample in samples.items() if sample.founder and sample.superpop == "EUR"}

    def read_list(spec, defaults):
        if spec is None:
            return defaults
        path, raw = spec
        ids = {key for key, _ in _sample_rows(raw, path, {"IID"})}
        if ids - samples.keys():
            raise ValueError(f"{path}: unknown sample IDs {sorted(ids - samples.keys())}")
        if any(samples[key].superpop != "EUR" for key in ids):
            raise ValueError(f"{path}: expected EUR samples in this reference panel")
        return ids

    if scoring is None and reference is None and any(
        sample.superpop != "EUR" for sample in samples.values()
    ):
        raise ValueError("Default sample policy requires an EUR reference panel")
    selected = read_list(scoring, founders)
    calibration = read_list(reference, founders)
    if not calibration or not calibration <= selected:
        raise ValueError("Reference sample IDs must form a nonempty subset of scoring sample IDs")
    return selected, calibration
