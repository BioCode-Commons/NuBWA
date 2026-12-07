from pathlib import Path
import subprocess
import sys
import tempfile

from bam_regress import decoded


with tempfile.TemporaryDirectory(prefix='bam-long-cigar-') as tmp:
    fixture = Path(sys.argv[1]).resolve()
    sam = Path(tmp) / 'long.sam'
    bam = Path(tmp) / 'long.bam'
    for level in (0, 1, 12):
        subprocess.run([fixture, sam, bam, str(level)], check=True)
        expected = subprocess.check_output(['samtools', 'view', '-u', sam])
        assert decoded(bam.read_bytes()) == decoded(expected), level
        recovered = subprocess.check_output(['samtools', 'view', bam]).splitlines()
        assert len(recovered) == 3, len(recovered)
        for record, ops in zip(recovered, (65535, 65536, 70701)):
            fields = record.split(b'\t')
            assert int(fields[0]) == ops
            assert sum(base in b'MID' for base in fields[5]) == ops
