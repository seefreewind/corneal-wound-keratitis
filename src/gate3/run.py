"""Execute only the authorized Gate 3 stages; no Phase 4 launch."""
import subprocess
import sys

from common import OUT, ROOT


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    for stage in ['prepare','scores','overlap','residual','comparison','summarize','report','seal']:
        print('Gate3 stage:',stage,flush=True)
        with (OUT/(stage+'.log')).open('w') as f:
            subprocess.run([sys.executable,str(ROOT/f'src/gate3/{stage}.py')],cwd=ROOT,
                           stdout=f,stderr=subprocess.STDOUT,check=True)
    print('Gate3 complete; run verify.py. Phase4 has not started.',flush=True)


if __name__=='__main__':
    main()
