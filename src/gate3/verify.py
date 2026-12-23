"""Observe required verification, refresh report and seal, then check the final artifacts."""
import re
import subprocess
import time

from common import OUT, ROOT, save
from report import run
from seal import main as seal


def main():
    start = time.monotonic()
    observed = {}
    for name,command in [('ruff',[str(ROOT/'.venv/bin/ruff'),'check','src/','tests/']),
                         ('pytest',[str(ROOT/'.venv/bin/pytest'),'-v'])]:
        path = OUT/(name+'_verification.log')
        with path.open('w') as f:
            result = subprocess.run(command,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
        observed[name+'_exit_code'] = result.returncode
        observed[name+'_log'] = str(path.relative_to(ROOT))
        if name=='pytest':
            text = path.read_text()
            for label in ['passed','skipped']:
                m = re.search(r'(\d+) '+label,text)
                observed['pytest_'+label] = int(m.group(1)) if m else 0
        print(name,'exit',result.returncode,flush=True)
        if result.returncode:
            print(path.read_text()[-9000:],flush=True)
            raise SystemExit(result.returncode)
    observed['elapsed_seconds'] = round(time.monotonic()-start,2)
    save('verification_observed.json',observed)
    run()
    seal()
    with (OUT/'post_report_verification.log').open('w') as f:
        result = subprocess.run([str(ROOT/'.venv/bin/pytest'),
            'tests/test_gate3_integrity.py::test_final_seal_and_prior_manifests_unchanged',
            'tests/test_gate3_integrity.py::test_attenuation_not_clipped_and_replication_no_fabricated_top15','-v'],
            cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
    print('Post-report verification exit',result.returncode,flush=True)
    raise SystemExit(result.returncode)


if __name__=='__main__':
    main()
