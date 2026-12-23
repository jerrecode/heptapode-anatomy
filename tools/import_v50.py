"""Import the original V50 ZIP without changing internal paths."""
import argparse, hashlib, pathlib, shutil, tempfile, zipfile
ROOT = pathlib.Path(__file__).resolve().parents[1]
EXPECTED = "6fb7a6306a2e051233c3bc97a9f8ae6371dc4fe92e5afb21d8252ae375780f0a"
def main():
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=pathlib.Path)
    a = p.parse_args()
    with a.archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != EXPECTED:
            raise SystemExit("Archive checksum mismatch")
    dest = ROOT / "versions" / "v50"
    if dest.exists():
        raise SystemExit("Destination already exists; refusing overwrite")
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        with zipfile.ZipFile(a.archive) as z:
            if z.testzip() is not None:
                raise SystemExit("ZIP integrity failure")
            for info in z.infolist():
                path = pathlib.PurePosixPath(info.filename)
                if not path.parts or path.parts[0] != "heptapod_v50" or ".." in path.parts or path.is_absolute():
                    raise SystemExit("Unexpected archive path")
            z.extractall(tmp)
        pathlib.Path(tmp, "heptapod_v50").rename(dest)
    print("Imported:", dest)
    print("Review git status, then git add versions/v50 and commit.")
if __name__ == "__main__":
    main()
