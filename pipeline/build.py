"""
Make the release files of a library: download, process, check, pack.

The names have a convention: <library>-pointwise-<temperature>-v<version>-<format>.tar.gz, in the release
<library>-pointwise-v<version>.
"""

import hashlib
import os
import shutil
import struct
import sys
import tarfile
import tomllib
import zlib
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from importlib.metadata import version as package_version
from pathlib import Path

import rustjoy
from rustjoy.pipeline import Pipeline

from . import pointwise
from .download import Source, download, files, sha256

BUILD = Path("build")
FORMATS = "endf", "json"
KIND = "pointwise"
LOCK = Path(__file__).parents[1] / "uv.lock"


@dataclass(frozen=True)
class Library:
    id: str
    label: str
    version: int  # of this data: one higher for each new release, for any reason. It is not the version of the library
    source: Source
    licence: str  # of the original data
    citation: str
    temperatures: list[float]  # K
    recipe: Pipeline
    targets: int  # the number of targets that the library must have

    @property
    def release(self) -> str:
        """the tag of the GitHub release"""
        return f"{self.id}-{KIND}-v{self.version}"

    def name(self, form: str, temperature: float) -> str:
        """the name of an archive, and of the folder in it. The temperature has no decimals: 293K for 293.6 K"""
        return f"{self.id}-{KIND}-{int(temperature)}K-v{self.version}-{form}"


class Archive:
    """A tar.gz file. The same data gives the same bytes: no times, no users, and the order of the source. Many processes can
    each compress a part of it: the parts are one after the other in one gzip stream, so each program can read it"""

    def __init__(self, folder: Path, name: str):
        self.path = folder / f"{name}.tar.gz"
        self.file = self.path.open("wb")
        self.file.write(b"\x1f\x8b\x08" + bytes(6) + b"\xff")  # gzip, with no time and no system
        self.sha256 = hashlib.sha256()  # of the tar file
        self.crc = self.size = 0

    def add(self, part: bytes):
        self.file.write(part)
        tar = zlib.decompressobj(-zlib.MAX_WBITS).decompress(part)
        self.sha256.update(tar)
        self.crc = zlib.crc32(tar, self.crc)
        self.size += len(tar)

    def close(self):
        self.add(compress(bytes(2 * tarfile.BLOCKSIZE)))  # the end of a tar file
        self.file.write(compress(b"", zlib.Z_FINISH) + struct.pack("<II", self.crc, self.size % 2 ** 32))
        self.file.close()

    @staticmethod
    def part(folder: str, files: dict[str, bytes]) -> bytes:
        """these files, as a part of an archive"""
        tar = bytearray()
        for name, data in files.items():
            member = tarfile.TarInfo(f"{folder}/{name}")  # its time is 0, and its users are empty
            member.size = len(data)
            tar += member.tobuf(tarfile.PAX_FORMAT) + data + bytes(-len(data) % tarfile.BLOCKSIZE)
        return compress(tar)


def compress(data: bytes, end: int = zlib.Z_FULL_FLUSH) -> bytes:
    """a part of a deflate stream. With Z_FULL_FLUSH, another part can follow it"""
    stream = zlib.compressobj(6, zlib.DEFLATED, -zlib.MAX_WBITS)
    return stream.compress(data) + stream.flush(end)


def process(library: Library, data: bytes) -> dict:
    """{temperature: (ZAI, number of points, {format: part of its archive})} of one file of the library"""
    targets = pointwise.process(data, library.recipe, library.release)
    if targets and targets.keys() != set(library.temperatures):
        raise ValueError(f"the temperatures are {sorted(targets)} K, not {library.temperatures} K")
    return {t: (x.zai, x.points, {form: Archive.part(library.name(form, t), getattr(x, form)) for form in FORMATS})
            for t, x in targets.items()}


def in_order(library: Library, archive: Path):
    """the name of each file of the library, and its task. Only some files are in the memory at one time"""
    workers = os.cpu_count()
    with ProcessPoolExecutor(workers) as pool:
        tasks = deque()
        for file, data in files(archive):
            tasks.append((file, pool.submit(process, library, data)))
            if len(tasks) > 4 * workers:
                yield tasks.popleft()
        yield from tasks


def tools() -> dict:
    """the tools of this build. The SHA-256 is that of the source package of rustjoy on PyPI, from uv.lock"""
    locked = {package["name"]: package for package in tomllib.loads(LOCK.read_text())["package"]}
    for name in ("rustjoy", "numpy", "endf-parserpy"):
        if package_version(name) != locked[name]["version"]:
            raise SystemExit(f"{name} is not version {locked[name]['version']}: use uv run")
    if not rustjoy.PURE_LIBM:
        raise SystemExit("this rustjoy does not give the same results on each system: use uv run, which builds it with "
                         "pure-libm")
    return {
        "rustjoy": {"version": locked["rustjoy"]["version"], "features": ["pure-libm"],
                    "sha256": locked["rustjoy"]["sdist"]["hash"].removeprefix("sha256:")},
        "numpy": {"version": locked["numpy"]["version"]}}


def notice(library: Library, temperature: float) -> str:
    """the origin and the licence of the data, for the release file"""
    broadened = f"broadened to {temperature:g} K, " if temperature else ""
    return f"""{library.label}: pointwise neutron cross sections at {temperature:g} K

Made from: {library.source.url}
Cite: {library.citation}
Licence of the original data: {library.licence}

Changes: the cross sections were reconstructed from the resonance parameters, {broadened}and
written as pointwise ENDF-6 files and as JSON files (with fewer points). This is not an official file of the publisher, and
the publisher does not endorse it.

https://github.com/nuclidahq/datasets, release {library.release}. The MIT licence of that repository is for its code, not for
this data.
"""


def description(library: Library, script: Path, temperature: float, points: dict) -> dict[str, bytes]:
    """the files that describe the data of one temperature, and the script that made it"""
    return {"NOTICE.txt": notice(library, temperature).encode(), script.name: script.read_bytes(), "library.json": pointwise.dump({
        "id": library.id, "label": library.label, "release": library.release, "temperature": temperature,
        "points": sum(points.values()), "targets": sorted(points),
        "source": {"url": library.source.url, "sha256": library.source.sha256},
        "licence": library.licence, "citation": library.citation,
        "script": script.name, "recipe": repr(library.recipe), **tools()})}


def write_sums(path: Path, sums: dict[str, str]):
    path.write_bytes("".join(f"{value}  {name}\n" for name, value in sorted(sums.items())).encode())


def build(library: Library, script: str):
    """make build/pointwise/<id>/release/: one archive for each format and temperature, the script of the library, and the
    checksums"""
    script = Path(script)
    tools()
    source = download(library.source, BUILD / "downloads")
    work = BUILD / KIND / library.id
    if work.exists():
        shutil.rmtree(work)
    release = work / "release"
    release.mkdir(parents=True)

    archives = {(form, t): Archive(release, library.name(form, t)) for form in FORMATS for t in library.temperatures}
    points, failed = {t: {} for t in library.temperatures}, []
    for done, (file, task) in enumerate(in_order(library, source), 1):
        try:
            for t, (zai, n, parts) in task.result().items():
                if zai in points[t]:
                    raise ValueError(f"a second evaluation of {zai}")
                points[t][zai] = n
                for form, part in parts.items():
                    archives[form, t].add(part)
        except Exception as error:
            failed.append(f"{file}: {error}")
        if done % 50 == 0:
            print(f"{done} files", file=sys.stderr, flush=True)
    for (form, t), archive in archives.items():
        archive.add(Archive.part(library.name(form, t), description(library, script, t, points[t])))
        archive.close()

    # the checksums are the sign of a complete build
    if failed:
        raise SystemExit("\n".join([f"{len(failed)} files failed:", *failed]))
    for t, found in points.items():
        if len(found) != library.targets:
            raise SystemExit(f"{len(found)} targets, but {library.label} has {library.targets}")
        print(f"{library.release}, {t:g} K: {len(found)} targets, {sum(found.values())} points")
    (release / f"{library.release}.py").write_bytes(script.read_bytes())
    # gzip can give other bytes on another system, but the tar files are the same
    write_sums(release / "SHA256SUMS-tar", {x.path.stem: x.sha256.hexdigest() for x in archives.values()})
    write_sums(release / "SHA256SUMS", {path.name: sha256(path) for path in release.iterdir()})
    (work / "tag").write_text(library.release)
