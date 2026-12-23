"""Read existing immutable GEO SOFT records and sample/platform tables."""
from io import StringIO

import pandas as pd

from common import ROOT


def load(gse):
    records = []
    current = None
    table = None
    for line in (ROOT/f'data/raw/metadata/{gse}.soft').open():
        if line.startswith('^'):
            kind,acc = line.rstrip('\r\n')[1:].split(' = ',1)
            current = {'kind':kind,'accession':acc}
            records.append(current)
        elif line.startswith('!') and ' = ' in line:
            k,v = line.rstrip('\r\n')[1:].split(' = ',1)
            current.setdefault(k,[]).append(v)
        elif line.startswith(('!sample_table_begin','!platform_table_begin')):
            table = []
        elif line.startswith(('!sample_table_end','!platform_table_end')):
            if table:
                current['table'] = pd.read_csv(StringIO(''.join(table)),sep='\t',dtype=str,keep_default_na=False)
            table = None
        elif table is not None:
            table.append(line)
    return records
