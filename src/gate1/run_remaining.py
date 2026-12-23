"""Overlap completed-library QC with ingestion, then run sequential checkpoints."""
import os
import json
import subprocess
import time

from common import LOG, OUT, ROOT
from process import main as process_main, qc


def main():
    os.environ.setdefault('NUMBA_NUM_THREADS','2')
    while True:
        for path in sorted(OUT.glob('GSM*_counts.h5ad')):
            if path.name.startswith('._') or time.time()-path.stat().st_mtime<15:
                continue
            summary = OUT/path.name.replace('_counts.h5ad','_qc_summary.json')
            previous = json.loads(summary.read_text()) if summary.exists() else {}
            needs_qc = previous.get('doublet_status')!='AUTOMATIC_THRESHOLD' or previous.get('count_feature_policy')!='ALL_NATIVE_FEATURES_RETAINED'
            if needs_qc:
                try:
                    qc(path)
                except OSError as exc:
                    LOG.warning('Counts file still being finalized: %s: %s',path.name,exc)
        done = [p for p in OUT.glob('GSM*_qc.h5ad') if not p.name.startswith('._')]
        if len(done)==20:
            break
        time.sleep(15)
    process_main()
    finish_after_annotation()


def finish_after_annotation():
    from refresh_audits import main as refresh_main
    refresh_main()
    from effects import main as effects_main
    effects_main()
    from report import main as report_main
    report_main()
    from seal import main as seal_main
    seal_main()
    python = ROOT/'.venv/bin/python'
    with (OUT/'verification.log').open('w') as log:
        lint = subprocess.run([str(ROOT/'.venv/bin/ruff'),'check','src/','tests/'],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        test = subprocess.run([str(python),'-m','pytest','-v'],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
    LOG.info('Verification complete: ruff=%d pytest=%d',lint.returncode,test.returncode)


if __name__=='__main__':
    main()
