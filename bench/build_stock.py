import hashlib
import difflib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from policy import *

def main():
    source, dest = ROOT / 'build/stock-src', ROOT / 'build/stock'
    dest.mkdir(parents=True, exist_ok=True)
    with heavy_lock():
        scope_probe(ROOT / 'logs/build-scope-preflight.log')
        if not source.exists():
            shutil.copytree(ROOT / 'upstream', source, symlinks=True)
        describe = subprocess.check_output(['git', '-C', str(ROOT/'upstream'), 'describe', '--always', '--dirty', '--tags'], text=True).strip()
        commit = subprocess.check_output(['git', '-C', str(ROOT/'upstream'), 'rev-parse', 'HEAD'], text=True).strip()
        tracked = subprocess.check_output(['git', '-C', str(ROOT/'upstream'), 'ls-files', '--recurse-submodules', '-z']).decode().split('\0')
        diffs = []
        changed = []
        for name in filter(None, tracked):
            old, new = ROOT/'upstream'/name, source/name
            if old.read_bytes() != new.read_bytes():
                changed.append(name)
                diffs.extend(difflib.unified_diff(old.read_text().splitlines(keepends=True),
                                                new.read_text().splitlines(keepends=True),
                                                fromfile='a/'+name, tofile='b/'+name))
        if changed:
            (dest/'source.patch').write_text(''.join(diffs))
            (dest/'PATCHES.md').write_text('# Stock build patches\n\nCompile fixes in source.patch affect: '+', '.join(changed)+'.\n')
        else:
            (dest/'PATCHES.md').write_text('# Stock build patches\n\nNo source patches applied.\n')
        for arch, suffix in [('avx512', 'avx512bw'), ('avx2', 'avx2')]:
            disk_check(2*GIB)
            check_memory()
            with (ROOT / f'logs/build-{arch}-clean.log').open('w') as log:
                run_capped(['nice', '-n', '19', 'make', '-C', source, 'clean'], '158-161', stdout=log, stderr=subprocess.STDOUT, check=True)
            check_memory()
            name = f'bwa-mem2.{suffix}'
            with (ROOT / f'logs/build-{arch}.log').open('w') as log:
                run_capped(['nice', '-n', '19', 'make', '-C', source, '-j4', f'arch={arch}',
                                             'CC=gcc-15', 'CXX=g++-15', f'EXE={name}', 'all'], '158-161',
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            shutil.copy2(source / name, dest / name)
            provenance = dict(git_describe=describe, git_commit=commit, source=str(source),
                              compiler=subprocess.check_output(['gcc-15', '--version'], text=True).splitlines()[0],
                              arch=arch, make_jobs=4, patches=changed)
            (dest / (name+'.source.json')).write_text(json.dumps(provenance, indent=2)+'\n')

if __name__ == '__main__':
    try:
        main()
    except (ValueError, RuntimeError, subprocess.CalledProcessError) as e:
        sys.exit(str(e))
