"""Build the optional Windows native exact transport against python-flint's own DLL."""
from pathlib import Path
import subprocess,re
root=Path(__file__).resolve().parents[1]


def build():
    p=root/"build"
    source=root/"src"/"v20rthree_native.cpp"
    dll,=(p/"lib"/"python_flint.libs").glob("libflint*.dll")
    names=sorted(set(re.findall(r"(fmpz_\w+)\(",source.read_text(encoding="utf8"))))
    spec=p/"v20rthree_native.def"
    impl=p/"v20rthree_native.a"
    out=p/"v20rthree_integer.dll"
    spec.write_text("EXPORTS\n"+"\n".join(names)+"\n",encoding="ascii")
    subprocess.run(["dlltool","-D",dll.name,"-d",spec.name,"-l",impl.name],check=True,cwd=p)
    subprocess.run(["g++","-std=c++17","-shared","-O3","-static-libgcc","-static-libstdc++",
                    "-o",str(out),str(source),str(impl)],check=True,cwd=p)
    print(out)


if __name__=="__main__":
    build()
