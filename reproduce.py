"""Rebuild all exact certificates, interval checks and the Lean axiom audit."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(command, *, cwd=ROOT):
    print('>', Path(command[0]).stem, *command[1:], flush=True)
    subprocess.run(command, cwd=cwd, check=True)


def windows_proofwidgets(lake, directory):
    # Lake 4.19 reads verbose tar listings as UTF-8. Windows bsdtar can use
    # the system code page for dates even when the archive paths are ASCII.
    result = subprocess.run([lake, '-v', 'build', 'proofwidgets:release'], cwd=directory,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode == 0:
        return
    if b"failed to execute 'tar': Tried to read from handle containing non UTF-8 data" not in result.stdout:
        print(result.stdout.decode('utf-8', errors='replace'), flush=True)
        result.check_returncode()
    package = directory / '.lake/packages/proofwidgets/.lake'
    # Lake has already fetched the pinned archive and created its build dir.
    # Repeat the full extraction quietly, so no localized listing is decoded.
    try:
        run(['tar', '-xzf', 'ProofWidgets4.tar.gz', '-C', 'build'], cwd=package)
    except BaseException:
        # Lake writes the download trace before extraction; invalidate it on failure.
        (package / 'ProofWidgets4.tar.gz.trace').unlink(missing_ok=True)
        raise


def lean_check():
    directory=ROOT/'lean'
    lake=shutil.which('lake') or str(Path.home()/'.elan'/'bin'/('lake.exe' if os.name=='nt' else 'lake'))
    if os.name == 'nt':
        windows_proofwidgets(lake, directory)
    run([lake,'exe','cache','get'],cwd=directory)
    run([lake,'--wfail','build'],cwd=directory)
    files=[f for f in directory.glob('*.lean') if f.name!='AxiomAudit.lean']
    declarations=set()
    for f in files:
        text=f.read_text(encoding='utf-8-sig')
        assert not re.search(r'\b(sorry|admit|native_decide|axiom)\b',text)
        declarations.update(re.findall(r'^theorem (\w+)',text,re.M))
    output=subprocess.check_output([lake,'env','lean','AxiomAudit.lean'],cwd=directory,text=True,encoding='utf8')
    print(output,flush=True)
    audited=set()
    for name,axioms in re.findall(r"'SpinAdaptedCC\.(\w+)' depends on axioms: \[([^\]]*)\]",output):
        assert set(re.findall(r'[\w.]+',axioms)) <= {'propext','Classical.choice','Quot.sound'}
        audited.add(name)
    audited.update(re.findall(r"'SpinAdaptedCC\.(\w+)' does not depend on any axioms",output))
    assert audited==declarations,(audited^declarations)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only',choices=['python','julia','lean','six-physical-lower'])
    parser.add_argument('--threads',type=int,default=min(8,os.cpu_count() or 1))
    parser.add_argument('--dimensions-only',action='store_true')
    parser.add_argument('--lean-only',action='store_true')
    parser.add_argument('--m4-only',action='store_true')
    args=parser.parse_args()
    if args.dimensions_only:
        run([sys.executable,'scripts/dimension_audit.py']);return
    if args.lean_only:
        lean_check();return
    if args.only in (None,'python'):
        for script in ['dimension_audit.py','m4_elimination.py','check_geometry.py','six_fiber.py','g20.py',
                       'physical_boundary.py','conic.py','ccs_chern.py','ccs_dense.py','ranks.py']:
            run([sys.executable,'scripts/'+script]+(['--check'] if script=='ranks.py' else []))
    if args.only in (None,'julia','six-physical-lower'):
        julia=shutil.which('julia') or 'julia'
        cli=[julia,'--startup-file=no','--project=.',f'--threads={args.threads}']
        run([*cli,'-e','using Pkg; Pkg.instantiate()'])
        if args.only == 'six-physical-lower':
            run([*cli,'experiments/m6_physical_lower.jl']);return
        run([*cli,'experiments/lifted.jl','4'])
        if args.m4_only:return
        run([*cli,'experiments/lifted.jl','5'])
        run([*cli,'experiments/m6_physical_lower.jl'])
        run([*cli,'experiments/ccs_physical.jl','2,4','2,5','2,6','3,6'])
        for case in ['2,4','2,5','2,6']:
            run([*cli,'experiments/ccs_dense.jl',case])
    if args.only in (None,'lean'):lean_check()

if __name__=='__main__':main()
