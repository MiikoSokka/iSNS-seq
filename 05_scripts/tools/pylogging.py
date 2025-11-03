# Logging functions for Python notebooks
# usage:
# write_figure_log(fig_path, __file__, extras={"binSize":50,"norm":"RPKM","ref":"sacCer3"}, inputs=[...])

import os, sys, platform, hashlib, subprocess, json
from importlib import metadata as importlib_metadata

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for ch in iter(lambda: f.read(1<<20), b''):
            h.update(ch)
    return h.hexdigest()

def _git_info(path):
    try:
        root = subprocess.check_output(["git","-C",path,"rev-parse","--show-toplevel"], text=True).strip()
        branch = subprocess.check_output(["git","-C",path,"rev-parse","--abbrev-ref","HEAD"], text=True).strip()
        commit = subprocess.check_output(["git","-C",path,"describe","--always","--dirty","--tags"], text=True).strip()
        return root, branch, commit
    except Exception:
        return "NA","NA","NA"

def write_figure_log(fig_path, script_path, extras=None, inputs=None, pkgs=("matplotlib","pandas","numpy","pybedtools")):
    os.makedirs(os.path.dirname(fig_path), exist_ok=True)
    log_path = os.path.splitext(fig_path)[0] + ".log"
    proj = os.getenv("PROJECT_ROOT", os.getcwd())
    gitroot, gbranch, gcommit = _git_info(proj)
    pkgvers = {p: (importlib_metadata.version(p) if p in importlib_metadata.packages_distributions() else "NA")
               for p in pkgs}
    data = {
        "figure_path": os.path.abspath(fig_path),
        "figure_sha256": sha256(fig_path) if os.path.exists(fig_path) else "NA",
        "generated_at": subprocess.check_output(["date","-u","+%Y-%m-%dT%H:%M:%SZ"], text=True).strip(),
        "user": os.getenv("USER","NA"),
        "host": platform.node(),
        "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "python": sys.version.split()[0],
        "conda_env": os.getenv("CONDA_DEFAULT_ENV","NA"),
        "project_root": proj,
        "script_path": os.path.abspath(script_path),
        "git_root": gitroot, "git_branch": gbranch, "git_commit": gcommit,
        "packages": pkgvers,
        "extras": extras or {}
    }
    if inputs:
        data["inputs"] = [{"path": os.path.abspath(p), "sha256": sha256(p) if os.path.exists(p) else "NA"} for p in inputs]
    with open(log_path, "w") as f:
        for k,v in data.items():
            if isinstance(v,(dict,list)): f.write(f"{k}: {json.dumps(v, separators=(',',':'))}\n")
            else: f.write(f"{k}: {v}\n")
    print(f"wrote {log_path}")
