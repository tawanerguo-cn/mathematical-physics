"""Restore and verify the v20 EEC results in the unmodified source tree."""
import argparse
import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
RELEASE = "https://github.com/tawanerguo-cn/mathematical-physics/releases/download/eec-v20/"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--original", action="store_true", help="use the original EEC-NNLO v20 release")
    source.add_argument("--archives", type=Path, metavar="DIR", help="read the 30 v20 ZIP files from a local directory")
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location("eec_restore", HERE / "source" / "fetch_results.py")
    restore = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(restore)
    if args.archives is not None:
        folder = args.archives.resolve()
        if not folder.is_dir():
            parser.error("--archives must name an existing directory")
        restore.BASE = folder.as_uri().rstrip("/") + "/"
    elif not args.original:
        restore.BASE = RELEASE
    restore.restore()


if __name__ == "__main__":
    main()
