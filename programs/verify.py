"""Run all nine replication modules as separate processes."""
import subprocess, sys
from pathlib import Path
if not __debug__:raise SystemExit('Run without optimization flags')
for script in ('large_news.py','support.py','nonlinear.py','policy_bounds.py','distribution.py','saving_check.py','states.py','feedback.py','independent_feedback.py'):
    print('---',script,'---',flush=True)
    subprocess.run([sys.executable,'-B',script],cwd=Path(__file__).resolve().parent,check=True)
print('ALL NINE MODULES PASSED')
