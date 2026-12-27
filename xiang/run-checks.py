"""Run this audit's calculations with the supplied repository as the data source."""
from pathlib import Path
from hashlib import sha256
import sys, subprocess
if not __debug__ or sys.version_info<(3,9):
    raise SystemExit('Use Python 3.9 or later with assertions enabled.')
root = Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
folder = Path(__file__).resolve().parent
data = root/'submission/inputs/fermionic_v1/cylinder/checks/data.json'
if sha256(data.read_bytes()).hexdigest() != '3ce99ddce378a00176fe4bc47d3a2e69816e6ee6b4314b338064aae22cf26964':
    raise SystemExit('The cylinder data do not match the audited revision.')
for cmd in [('residual_test.py',),('boson_ordered.py','68'),('boson_90.py',),
            ('cylinder_scalar.py',str(data)),('cylinder_interval.py',str(data)),('transfer_bound.py',)]:
    print('\nRunning',cmd[0],flush=True)
    subprocess.run([sys.executable,'-B',str(folder/cmd[0]),*cmd[1:]],check=True)
print('\nAll supplementary checks passed.')
