"""Run the exact authorized checks, record actual observations, refresh report and seal."""
import re
import subprocess
import time

from common import OUT, ROOT, save_json
from report import run
from seal import main as seal


def main():
    observed = {}
    start = time.monotonic()
    commands = [('ruff',[str(ROOT/'.venv/bin/ruff'),'check','src/','tests/']),
                ('pytest',[str(ROOT/'.venv/bin/pytest'),'-v'])]
    for label,command in commands:
        path = OUT/('gate2_'+label+'_verification.log')
        with path.open('w') as f:
            result = subprocess.run(command,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
        observed[label+'_exit_code'] = result.returncode
        observed[label+'_log'] = str(path.relative_to(ROOT))
        output = path.read_text()
        if label=='pytest':
            observed['pytest_passed'] = int(re.search(r'(\d+) passed',output).group(1)) if re.search(r'(\d+) passed',output) else 0
            observed['pytest_skipped'] = int(re.search(r'(\d+) skipped',output).group(1)) if re.search(r'(\d+) skipped',output) else 0
        print(label,'exit',result.returncode,flush=True)
        if result.returncode:
            print(output[-6000:],flush=True)
            raise SystemExit(result.returncode)
    observed['elapsed_seconds'] = round(time.monotonic()-start,2)
    save_json('gate2_verification_observed.json',observed)
    run()
    seal()
    with (OUT/'gate2_post_report_verification.log').open('w') as f:
        result = subprocess.run([str(ROOT/'.venv/bin/pytest'),
            'tests/test_gate2_integrity.py::test_gate2_manifests_and_all_prior_seals_unchanged',
            'tests/test_gate2_integrity.py::test_deconvolution_sanity_and_correlations_are_verified_honestly','-v'],
            cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
    print('Post-report integrity checks exit',result.returncode,flush=True)
    raise SystemExit(result.returncode)


if __name__=='__main__':
    main()
