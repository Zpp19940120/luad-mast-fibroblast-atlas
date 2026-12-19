"""Offline source checks for maintainers. No study data required."""
from pathlib import Path
import ast
import argparse
import hashlib
import re
import shutil
import subprocess

base = Path(__file__).resolve().parent
sources = sorted([s for s in base.iterdir() if s.suffix in {".py", ".cpp", ".R"}])
parser = argparse.ArgumentParser()
parser.add_argument("--renew", action="store_true", help="Refresh hashes after a reviewed edit")
opts = parser.parse_args()
entries = []
for path in sources:
    data = path.read_bytes().replace(b"\r\n", b"\n")
    code = data.decode("utf-8")
    if path.suffix == ".py":
        ast.parse(code)
    if re.search(r"(?<![a-zA-Z])[A-Za-z]:[/\\]",code):
        raise SystemExit("Remove absolute drive names in "+path.name)
    entries.append(hashlib.sha256(data).hexdigest()+"  "+path.name)
if shutil.which("Rscript"):
    test = """invisible(try(Sys.setlocale('LC_CTYPE','Chinese (Simplified)_China.utf8'),silent=TRUE))
f <- list.files('.',pattern='[.]R$')
stopifnot(length(f)>0)
for(x in f) parse(file=x,encoding='UTF-8')
"""
    subprocess.run(["Rscript","--vanilla","-e",test],cwd=base,check=True)
    print("R syntax checked.")
else:
    print("Rscript unavailable. R syntax check skipped.")
manifest=base/"SHA256SUMS.txt"
if opts.renew:
    manifest.write_text("\n".join(entries)+"\n",encoding="utf-8")
elif manifest.read_text(encoding="utf-8").splitlines()!=entries:
    raise SystemExit("Source integrity check failed")
print("Verified",len(entries),"source files.")

