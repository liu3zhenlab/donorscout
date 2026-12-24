"""Check that the external programs are there."""
import re
import shutil
import subprocess
from pathlib import Path

from donorscout.common import DonorscoutError, env_with

# program, option giving its folder, how to ask for the version
PROGRAMS = [("fastp", "", "--version"), ("blastn", "", "-version"), ("makeblastdb", "", "-version"),
            ("spades.py", "spades_bin", "--version"), ("nucmer", "plot_bin", "--version"),
            ("show-coords", "plot_bin", ""), ("Rscript", "plot_bin", "--version"), ("perl", "plot_bin", "-v")]


def add_arguments(p):
    p.add_argument("dir", metavar="DIR", nargs="?", help="run folder; its config.yaml says where the programs are")
    p.add_argument("--spades-bin", help="folder holding spades.py, if it is not on PATH")
    p.add_argument("--plot-bin", help="folder holding MUMmer 4 and R, if they are not on PATH")
    p.add_argument("--homotools-dir", help="Homotools folder, holding homostack")


def find_programs(tools):
    """Return [(program, path or None, version, problem)]."""
    found = []
    for name, option, ask in PROGRAMS:
        env = env_with(tools.get(option) or "")
        path = shutil.which(name, path=env["PATH"])
        version, problem = "", ""
        if not path:
            problem = "not found" + (f"; use --{option.replace('_', '-')}" if option else "")
        elif ask:
            r = subprocess.run([path, ask], env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            m = re.search(r"\d+\.\d+[\w.]*", r.stdout)
            version = m[0] if m else "?"
            if name == "nucmer" and version.startswith("3"):
                problem = "homostack needs MUMmer 4; use --plot-bin"
        found.append((name, path, version, problem))
    home = tools.get("homotools_dir")
    path = Path(home) / "homostack" if home else None
    ok = path is not None and path.is_file()
    found.append(("homostack", path if ok else None, "", "" if ok else "not found; use --homotools-dir"))
    return found


def require(tools):
    bad = [f"  {name}: {problem}" for name, _, _, problem in find_programs(tools) if problem]
    if bad:
        raise DonorscoutError("some programs are missing or too old:\n" + "\n".join(bad))


def main(a):
    tools = {}
    if a.dir:
        import yaml
        tools = yaml.safe_load((Path(a.dir) / "config.yaml").read_text())["tools"]
    tools.update({k: getattr(a, k) for k in ("spades_bin", "plot_bin", "homotools_dir") if getattr(a, k)})
    found = find_programs(tools)
    for name, path, version, problem in found:
        print(f"{'PROBLEM' if problem else 'ok':8}{name:12} {version:10} {path or ''} {problem}".rstrip())
    return int(any(f[3] for f in found))
