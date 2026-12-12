"""Run every python-flint (Arb) verification task and save logs to ../logs/.
No arguments needed -- just run:   python run_arb_all.py
Each task runs in its own process; a failure does not stop the others.
"""
import subprocess, sys, time, os
here = os.path.dirname(os.path.abspath(__file__))
logs = os.path.join(os.path.dirname(here), "logs"); os.makedirs(logs, exist_ok=True)
py = sys.executable
try:
    import flint; fv = flint.__version__
except Exception as e:
    sys.exit(f"python-flint is not importable ({e}). Run:  pip install python-flint")
import mpmath, sympy
with open(os.path.join(logs, "environment_arb.txt"), "w", encoding="utf-8") as f:
    f.write(f"python {sys.version}\npython-flint {fv}\nmpmath {mpmath.__version__}\nsympy {sympy.__version__}\n")
jobs = [("verify13_exact", ["verify13_exact.py", t]) for t in
        ["band B1","band B2a","band B2b","band B2c","band B2d","band B3a","band B3b",
         "tail135","small_s","alpha","p2"]]
# 'band X' must be passed as two arguments
jobs = [(n, [a[0]] + a[1].split()) for n, a in jobs]
jobs += [("verify_p2_tail", ["verify_p2_tail.py", "0.01", "0.01"]),
         ("verify_derivatives", ["verify_derivatives.py"])]
summary = []
for name, args in jobs:
    tag = "_".join(args[1:]) if len(args) > 1 else ""
    log = os.path.join(logs, f"{name}{'_'+tag if tag else ''}.log")
    print(f"== {' '.join(args)}", flush=True); t0 = time.time()
    with open(log, "w", encoding="utf-8") as f:
        r = subprocess.run([py] + args, cwd=here, stdout=f, stderr=subprocess.STDOUT,
                           env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    dt = time.time() - t0
    last = open(log, encoding="utf-8", errors="replace").read().strip().splitlines()[-1:] or [""]
    status = "OK" if r.returncode == 0 else f"EXIT {r.returncode}"
    summary.append((" ".join(args), status, f"{dt:.0f}s", last[0][:110]))
    print(f"   {status}  {dt:.0f}s  | {last[0][:110]}", flush=True)
with open(os.path.join(logs, "arb_summary.txt"), "w", encoding="utf-8") as f:
    for row in summary: f.write(" | ".join(row) + "\n")
print("\nDone. Summary saved to logs/arb_summary.txt")
