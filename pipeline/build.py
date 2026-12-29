"""
Make the release files of a library: download, process, check, pack.

The names have a convention: <library>-<kind>-<temperature>-v<version>-<format>.tar.gz, in the release
<library>-<kind>-v<version>. The kind is pointwise, groupwise, decay, nfy or sfy (the fission yields, by neutrons and
spontaneous). The last three have no temperature. All but the pointwise releases also have the ENDF files of all the nuclides in
one, for NIS: <...>.reac.gz, .dec.gz, .nfy.gz or .sfy.gz.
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

from . import decay, groupwise, pointwise, yields
from .download import Source, download, files, sha256

BUILD = Path("build")
FORMATS = "endf", "json"
KINDS = {"pointwise": pointwise.process, "groupwise": groupwise.process, "decay": decay.process, "nfy": yields.neutron,
         "sfy": yields.spontaneous}
TITLES = {"decay": "radioactive decay data", "nfy": "fission yields, for fission by neutrons",
          "sfy": "fission yields, for spontaneous fission"}
TAPES = {"groupwise": "reac", "decay": "dec", "nfy": "nfy", "sfy": "sfy"}  # the end of the name of the file for NIS
LOCK = Path(__file__).parents[1] / "uv.lock"


@dataclass(frozen=True)
class Library:
    id: str
    label: str
    version: int  # of this data: one higher for each new release, for any reason. It is not the version of the library
    source: Source
    licence: str  # of the original data
    citation: str
    targets: int  # the number of nuclides that the library must have
    kind: str = "pointwise"  # or another one of KINDS
    temperatures: tuple[float | None, ...] = (None,)  # K. None: the data has no temperature
    recipe: Pipeline | None = None  # None: there is no processing

    @property
    def release(self) -> str:
        """the tag of the GitHub release"""
        return f"{self.id}-{self.kind}-v{self.version}"

    def name(self, form: str, temperature: float | None) -> str:
        """the name of an archive, and of the folder in it"""
        return f"{self.base(temperature)}-{form}"

    def base(self, temperature: float | None) -> str:
        """The temperature has no decimals: 293K for 293.6 K"""
        return self.release if temperature is None else f"{self.id}-{self.kind}-{int(temperature)}K-v{self.version}"


class Gzip:
    """A gzip file. The same data gives the same bytes: no time, no system. Many processes can each compress a part of it: the
    parts are one after the other in one stream, so each program can read it"""

    def __init__(self, path: Path):
        self.path = path
        self.file = self.path.open("wb")
        self.file.write(b"\x1f\x8b\x08" + bytes(6) + b"\xff")  # with no time and no system
        self.sha256 = hashlib.sha256()  # of the contents
        self.crc = self.size = 0

    def add(self, part: bytes):
        self.file.write(part)
        data = zlib.decompressobj(-zlib.MAX_WBITS).decompress(part)
        self.sha256.update(data)
        self.crc = zlib.crc32(data, self.crc)
        self.size += len(data)

    def close(self):
        self.file.write(compress(b"", zlib.Z_FINISH) + struct.pack("<II", self.crc, self.size % 2 ** 32))
        self.file.close()


class Archive(Gzip):
    """A tar.gz file, with no times and no users, and in the order of the source"""

    def __init__(self, folder: Path, name: str):
        super().__init__(folder / f"{name}.tar.gz")

    def close(self):
        self.add(compress(bytes(2 * tarfile.BLOCKSIZE)))  # the end of a tar file
        super().close()

    @staticmethod
    def part(folder: str, files: dict[str, bytes]) -> bytes:
        """these files, as a part of an archive"""
        tar = bytearray()
        for name, data in files.items():
            member = tarfile.TarInfo(f"{folder}/{name}")  # its time is 0, and its users are empty
            member.size = len(data)
            tar += member.tobuf(tarfile.PAX_FORMAT) + data + bytes(-len(data) % tarfile.BLOCKSIZE)
        return compress(tar)


class Tape:
    """The ENDF files of all the nuclides in one, in the order of Z, A and isomer. The parts wait in a file until all are there"""

    def __init__(self, work: Path, path: Path, title: str):
        self.wait, self.path, self.title = (work / f"{path.stem}.part").open("w+b"), path, title
        self.places = {}  # {ZAI: the place and the size of its part}

    def add(self, zai: int, part: bytes):
        self.places[zai] = self.wait.tell(), len(part)
        self.wait.write(part)

    def close(self) -> Gzip:
        out = Gzip(self.path)
        out.add(compress(groupwise.tape_start(self.title)))
        for _, (place, size) in sorted(self.places.items()):
            self.wait.seek(place)
            out.add(self.wait.read(size))
        out.add(compress(groupwise.TAPE_END))
        out.close()
        self.wait.close()
        Path(self.wait.name).unlink()
        return out


def compress(data: bytes, end: int = zlib.Z_FULL_FLUSH) -> bytes:
    """a part of a deflate stream. With Z_FULL_FLUSH, another part can follow it"""
    stream = zlib.compressobj(6, zlib.DEFLATED, -zlib.MAX_WBITS)
    return stream.compress(data) + stream.flush(end)


def process(library: Library, data: bytes) -> dict:
    """{temperature: (ZAI, number of points, {format: part of its archive}, part of the tape)} of one file of the library"""
    targets = KINDS[library.kind](data, library.recipe, library.release)
    if targets and set(targets) != set(library.temperatures):
        raise ValueError(f"the temperatures are {sorted(targets)} K, not {library.temperatures} K")
    return {t: (x.zai, x.points, {form: Archive.part(library.name(form, t), getattr(x, form)) for form in FORMATS},
                compress(x.tape) if x.tape else None) for t, x in targets.items()}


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


def notice(library: Library, temperature: float | None) -> str:
    """the origin and the licence of the data, for the release file"""
    if library.recipe is None:
        title = f"{library.label}: {TITLES[library.kind]}"
        changes = """the data is in other formats, with the same values: one file for each nuclide, and a tape for NIS. This is not
an official file"""
    else:
        title = f"{library.label}: {library.kind} neutron cross sections at {temperature:g} K"
        changes = processing(library, temperature)
    return f"""{title}

Made from: {library.source.url}
Cite: {library.citation}
Licence of the original data: {library.licence}

Changes: {changes} of the publisher, and
the publisher does not endorse it.

https://github.com/nuclidahq/datasets, release {library.release}. The MIT licence of that repository is for its code, not for
this data.
"""


def processing(library: Library, temperature: float) -> str:
    """what was done with the cross sections"""
    broadened = f"broadened to {temperature:g} K, " if temperature else ""
    written = {"pointwise": "written as pointwise ENDF-6 files and as JSON files (with fewer points)",
               "groupwise": f"averaged in {groupwise.GROUPS} groups. Heating, damage and gas production were added"}[library.kind]
    return f"""the cross sections were reconstructed from the resonance parameters, {broadened}and
{written}. This is not an official file"""


def description(library: Library, script: Path, temperature: float, points: dict) -> dict[str, bytes]:
    """the files that describe the data of one temperature, and the script that made it"""
    return {"NOTICE.txt": notice(library, temperature).encode(), script.name: script.read_bytes(), "library.json": pointwise.dump({
        "id": library.id, "label": library.label, "release": library.release, **({} if temperature is None else {"temperature": temperature}),
        "points": sum(points.values()), "targets": sorted(points),
        "source": {"url": library.source.url, "sha256": library.source.sha256},
        "licence": library.licence, "citation": library.citation,
        "script": script.name, **({"recipe": repr(library.recipe), **tools()} if library.recipe else {}),
        **({"groups": groupwise.BOUNDS} if library.kind == "groupwise" else {})})}  # the bounds, eV


def write_sums(path: Path, sums: dict[str, str]):
    path.write_bytes("".join(f"{value}  {name}\n" for name, value in sorted(sums.items())).encode())


def build(library: Library, script: str):
    """make build/<kind>/<id>/release/: one archive for each format and temperature, the script of the library, and the
    checksums"""
    script = Path(script)
    tools()
    source = download(library.source, BUILD / "downloads")
    work = BUILD / library.kind / library.id
    if work.exists():
        shutil.rmtree(work)
    release = work / "release"
    release.mkdir(parents=True)

    archives = {(form, t): Archive(release, library.name(form, t)) for form in FORMATS for t in library.temperatures}
    title = f"{library.label}, {TITLES.get(library.kind) or f'{groupwise.GROUPS} groups'}, {library.release}"
    tapes = {t: Tape(work, release / f"{library.base(t)}.{TAPES[library.kind]}.gz", title) for t in library.temperatures
             } if library.kind in TAPES else {}
    points, failed = {t: {} for t in library.temperatures}, []
    for done, (file, task) in enumerate(in_order(library, source), 1):
        try:
            for t, (zai, n, parts, tape) in task.result().items():
                if zai in points[t]:
                    raise ValueError(f"a second evaluation of {zai}")
                points[t][zai] = n
                for form, part in parts.items():
                    archives[form, t].add(part)
                if tapes:
                    tapes[t].add(zai, tape)
        except Exception as error:
            failed.append(f"{file}: {error}")
        if done % 50 == 0:
            print(f"{done} files", file=sys.stderr, flush=True)
    for (form, t), archive in archives.items():
        archive.add(Archive.part(library.name(form, t), description(library, script, t, points[t])))
        archive.close()
    contents = [*archives.values(), *(tape.close() for tape in tapes.values())]

    # the checksums are the sign of a complete build
    if failed:
        raise SystemExit("\n".join([f"{len(failed)} files failed:", *failed]))
    for t, found in points.items():
        if len(found) != library.targets:
            raise SystemExit(f"{len(found)} targets, but {library.label} has {library.targets}")
        print(f"{library.base(t)}: {len(found)} targets, {sum(found.values())} points")
    (release / f"{library.release}.py").write_bytes(script.read_bytes())
    # gzip can give other bytes on another system, but the files in it are the same
    write_sums(release / "SHA256SUMS-tar", {x.path.stem: x.sha256.hexdigest() for x in contents})
    write_sums(release / "SHA256SUMS", {path.name: sha256(path) for path in release.iterdir()})
    (work / "tag").write_text(library.release)
