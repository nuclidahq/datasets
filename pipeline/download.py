"""Get the original files of a library, and check that they are the correct ones."""

import hashlib
import shutil
import sys
import tarfile
import urllib.request
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Source:
    """The archive (tar or zip) with the original files of a library, or one ENDF tape with all the nuclides."""
    url: str
    name: str
    sha256: str


def sha256(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def download(source: Source, folder: Path) -> Path:
    """the archive in folder. It is not downloaded again if it is there"""
    file = folder / source.name
    if not file.exists():
        print(f"download {source.url}", file=sys.stderr)
        folder.mkdir(parents=True, exist_ok=True)
        part = file.with_name(file.name + ".part")
        request = urllib.request.Request(source.url, headers={"User-Agent": "nuclida-datasets"})
        try:
            with urllib.request.urlopen(request, timeout=120) as response, part.open("wb") as out:
                shutil.copyfileobj(response, out, 1 << 20)
        except OSError as error:
            raise SystemExit(f"{source.url}: {error}. Download it another way, and put it in {file.as_posix()}") from error
        part.replace(file)
    found = sha256(file)
    if found != source.sha256:
        raise SystemExit(f"{file} is not the file of this release: its SHA-256 is {found}, not {source.sha256}. "
                         "Delete it to download it again")
    return file


def files(archive: Path) -> Iterator[tuple[str, bytes]]:
    """the name and the contents of each file in a tar or zip archive, or of each nuclide of an ENDF tape, one by one: nothing is
    unpacked to the disk"""
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as members:
            for member in members.infolist():
                if not member.is_dir():
                    yield member.filename, members.read(member)
    elif not tarfile.is_tarfile(archive):
        yield from nuclides(archive)
    else:
        with tarfile.open(archive, "r|*") as members:
            for member in members:
                if member.isfile():
                    yield member.name, members.extractfile(member).read()


def nuclides(tape: Path) -> Iterator[tuple[str, bytes]]:
    """the ENDF file of each nuclide (MAT) of a tape: its lines, and the first and the last lines of a tape"""
    start, end = (f"{'':66s}{mat:4d} 0  0    0\n".encode() for mat in (1, -1))
    found = []
    with tape.open("rb") as lines:
        for line in lines:
            line = line.rstrip(b"\r\n") + b"\n"
            if found and line[66:70] != found[-1][66:70]:  # the line between two nuclides
                yield f"MAT {int(found[0][66:70])}", b"".join([start, *found, start.replace(b"   1 0", b"   0 0"), end])
                found = []
            if found or line[70:75] == b" 1451":  # not the first line of the tape
                found.append(line)
    if found:
        raise ValueError(f"{tape.name} has no end")
