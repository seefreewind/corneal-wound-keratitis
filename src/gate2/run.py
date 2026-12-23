"""Authorized Phase 2 pipeline only; stops before Phase 3 regardless of gate result."""
import subprocess
import sys

from common import OUT, ROOT


def main():
    stages = ['download','extra_reference','cat_bridge','human','animal','deconvolution','rank_zscores','summarize','report','seal']
    for name in stages:
        print('Gate 2 stage:',name,flush=True)
        with (OUT/(name+'.log')).open('w') as f:
            subprocess.run([sys.executable,str(ROOT/f'src/gate2/{name}.py')],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)
    print('Phase 2 processing sealed; run verify.py. Phase 3 has not been launched.',flush=True)


if __name__=='__main__':
    main()
