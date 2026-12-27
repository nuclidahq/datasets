import tarfile

import pytest
from small import GOOD, SCRIPT, library

from pipeline import build


@pytest.fixture(scope="session")
def built(tmp_path_factory):
    """a full build: (its folder, SHA256SUMS of a first build, the folder with the unpacked archives)"""
    root = tmp_path_factory.mktemp("good")
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(root)
        small = library(root, GOOD)
        build(small, SCRIPT)
        first = (root / "build/pointwise/test1/release/SHA256SUMS").read_text()
        build(small, SCRIPT)
    work = root / "build/pointwise/test1"
    for file in (work / "release").glob("*.tar.gz"):
        with tarfile.open(file, "r|gz") as archive:  # as a stream: this needs one gzip stream, not many
            archive.extractall(root / "unpacked", filter="data")
    return work, first, root / "unpacked"
