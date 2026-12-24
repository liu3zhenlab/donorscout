"""Check that the external programs are there."""
import re
import shutil
import subprocess

from donorscout.common import DonorscoutError, program_env

# program, how to ask for the version
PROGRAMS = [("fastp", "--version"), ("spades.py", "--version"), ("blastn", "-version"), ("makeblastdb", "-version"),
            ("nucmer", "--version"), ("show-coords", ""), ("Rscript", "--version"), ("perl", "-v")]


def add_arguments(p):
    pass


def find_programs():
    """Return [(program, path, version, problem)]."""
    env, found = program_env(), []
    for name, ask in PROGRAMS:
        path = shutil.which(name, path=env["PATH"])
        version = ""
        if path and ask:
            r = subprocess.run([path, ask], env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            m = re.search(r"\d+\.\d+[\w.]*", r.stdout)
            version = m[0] if m else "?"
        problem = "" if path else "not found"
        if name == "nucmer" and version.startswith("3"):
            problem = "too old; MUMmer 4 is needed"
        found.append((name, path or "", version, problem))
    return found


def require():
    bad = [f"  {name}: {problem} {path}".rstrip() for name, path, _, problem in find_programs() if problem]
    if bad:
        raise DonorscoutError("some programs are missing or too old:\n" + "\n".join(bad) +
                              "\nThe conda environment described in the README has them all.")


def main(a):
    found = find_programs()
    for name, path, version, problem in found:
        print(f"{'PROBLEM' if problem else 'ok':8}{name:12} {version:10} {path} {problem}".rstrip())
    return int(any(f[3] for f in found))
