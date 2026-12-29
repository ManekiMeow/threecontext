"""Read the two immutable trees into an isolated temporary directory."""

from pathlib import Path
from subprocess import check_output
import tempfile

OPUS = "fead2246ba3df19a50d32b49069a981c6b6677e8"
ASTRA = "7f81bfb6664f49e3a8019bb6df8c50380dfc871d"
HERE = Path(__file__).resolve().parent


def git(*args):
    return check_output(["git", "-C", str(HERE), *args])


def unpack():
    directory = tempfile.TemporaryDirectory(prefix="ghz30_")
    for sha, folder, tree, extra in [
        (
            OPUS,
            "search/minimality_work/round10",
            "46d0906a67513118e59a0a7ec6002bcd2faaeef1",
            {
                "refine.py",
                "elementary/elem.py",
                "elementary/cert_leaf.json.gz",
                "elementary/cert_noleaf.json.gz",
                "elementary/conditions.txt",
            },
        ),
        (ASTRA, "search/degree30", "5e6ff1a406902cdb2ab6bf02c2cddc049d59472c", None),
    ]:
        rev = sha + ":" + folder
        if git("rev-parse", rev).decode().strip() != tree:
            raise ValueError("unexpected tree for " + rev)
        names = git("ls-tree", "--full-tree", "-r", "--name-only", rev).decode().splitlines()
        for name in names:
            if extra is None:
                if "/" in name or not name.endswith(".py"):
                    continue
            elif name not in extra:
                continue
            out = Path(directory.name) / folder / name
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(git("show", rev + "/" + name))
    return directory
