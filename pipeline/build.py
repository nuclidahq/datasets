"""Make the release files of a library: download, process, check, pack."""

import gzip
import os
import shutil
import sys
import tarfile
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass
from importlib.metadata import version as package_version
from pathlib import Path

from rustjoy.pipeline import Pipeline

from . import pointwise
from .download import Source, download, files, sha256

BUILD = Path("build")


@dataclass(frozen=True)
class Library:
    id: str
    label: str
    version: int
    source: Source
    licence: str  # of the original data
    citation: str
    temperature: float  # K
    recipe: Pipeline
    targets: int  # the number of targets that the library must have

    @property
    def release(self) -> str:
        """the tag of the GitHub release"""
        return f"{self.id}-v{self.version}"


def process_all(archive: Path, recipe, out: Path) -> dict:
    """{ZAI: number of points} of all the targets. One file that fails stops the build"""
    points, failed, tasks, done = {}, [], {}, 0

    def collect(finished):
        nonlocal done
        for task in finished:
            name = tasks.pop(task)
            try:
                if result := task.result():
                    points.update([result])
            except Exception as error:
                failed.append(f"{name}: {error}")
            done += 1
            if done % 50 == 0:
                print(f"{done} files", file=sys.stderr, flush=True)

    workers = os.cpu_count()
    with ProcessPoolExecutor(workers) as pool:
        for name, data in files(archive):
            # only some files wait in the memory
            if len(tasks) >= 2 * workers:
                collect(wait(tasks, return_when=FIRST_COMPLETED).done)
            tasks[pool.submit(pointwise.process, data, recipe, out)] = name
        collect(wait(tasks).done)
    if failed:
        raise SystemExit("\n".join([f"{len(failed)} files failed:", *sorted(failed)]))
    return dict(sorted(points.items()))


def notice(library: Library) -> str:
    """the origin and the licence of the data, for the release file"""
    return f"""{library.label}: pointwise neutron cross sections at {library.temperature} K

Made from: {library.source.url}
Cite: {library.citation}
Licence of the original data: {library.licence}

Changes: the cross sections were reconstructed from the resonance parameters, broadened to {library.temperature} K, thinned, and
written as JSON. This is not an official file of the publisher, and the publisher does not endorse it.

https://github.com/nuclidahq/datasets, release {library.release}. The MIT licence of that repository is for its code, not for
this data.
"""


def pack(folder: Path, file: Path):
    """folder as file (tar.gz). The same data gives the same bytes: no times, no users, and a fixed order"""
    def plain(member: tarfile.TarInfo) -> tarfile.TarInfo:
        member.uid = member.gid = member.mtime = 0
        member.uname = member.gname = ""
        member.mode = 0o755 if member.isdir() else 0o644
        return member

    with file.open("wb") as raw, gzip.GzipFile("", "wb", 9, raw, mtime=0) as packed, \
            tarfile.open(fileobj=packed, mode="w", format=tarfile.PAX_FORMAT) as archive:
        archive.add(folder, folder.name, filter=plain)  # tarfile sorts the files of a folder


def build(library: Library):
    """make build/<id>/release/ with the data and its checksum"""
    archive = download(library.source, BUILD / "downloads")
    work = BUILD / library.id
    if work.exists():
        shutil.rmtree(work)
    data, release = work / library.id, work / "release"
    for folder in (data, release):
        folder.mkdir(parents=True)

    points = process_all(archive, library.recipe, data)
    if len(points) != library.targets:
        raise SystemExit(f"{len(points)} targets, but {library.label} has {library.targets}")

    pointwise.dump(data / "library.json", {
        "id": library.id, "label": library.label, "release": library.release, "temperature": library.temperature,
        "points": sum(points.values()), "targets": list(points),
        "source": {"url": library.source.url, "sha256": library.source.sha256}, "licence": library.licence, "citation": library.citation,
        "recipe": repr(library.recipe), "rustjoy": package_version("rustjoy")})
    (data / "NOTICE.txt").write_text(notice(library))
    file = release / f"{library.id}-pointwise.tar.gz"
    pack(data, file)
    (release / "SHA256SUMS").write_text(f"{sha256(file)}  {file.name}\n")
    print(f"{file}: {library.release}, {len(points)} targets, {sum(points.values())} points, "
          f"{file.stat().st_size / 1e6:.0f} MB")
