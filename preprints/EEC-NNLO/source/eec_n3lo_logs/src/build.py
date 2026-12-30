"""Build the bounded integer double-description library with a C++17 compiler."""

import ctypes
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
(root / "build").mkdir(exist_ok=True)
win = sys.platform == "win32"
lib = root / "build" / ("dd24.dll" if win else "dd24.so")
flags = ["-static", "-Wl,--no-insert-timestamp"] if win else ["-fPIC"]
command = [
    os.environ.get("CXX", "g++"),
    "-O3",
    "-std=c++17",
    "-shared",
    *flags,
    "-o",
    str(lib),
    str(root / "src" / "dd.cpp"),
]
if __name__ == "__main__":
    subprocess.run(command, check=True)
    fn = ctypes.CDLL(str(lib)).eecdd
    print("Verified eecdd export in", lib)
