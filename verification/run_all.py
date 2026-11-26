"""Run every verification script, write logs/<name>.log and a summary; exit status 1 on any failure."""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ["check_lift.py", "check_mod7.py", "check_cohen.py", "check_projected_hecke.py",
           "check_mod5.py", "check_packets.py", "check_misc.py"]
os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
bad = 0
summary = []
for s in SCRIPTS:
    t = time.time()
    r = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
    out = r.stdout + r.stderr
    with open(os.path.join(HERE, "logs", s.replace(".py", ".log")), "w") as fh:
        fh.write(out)
    last = [l for l in out.splitlines() if l.startswith("--")]
    line = f"{s:28s} {last[-1] if last else 'CRASHED'}  ({time.time() - t:.1f} s)"
    summary.append(line)
    print(line, flush=True)
    bad += r.returncode != 0 or not last or " 0 failed" not in last[-1]
with open(os.path.join(HERE, "logs", "SUMMARY.txt"), "w") as fh:
    fh.write("\n".join(summary) + "\n")
sys.exit(1 if bad else 0)
