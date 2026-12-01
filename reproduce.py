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


def run(command, *, cwd=ROOT, env=None):
    print('>', Path(command[0]).stem, *command[1:], flush=True)
    subprocess.run(command, cwd=cwd, env=env, check=True)


def lean_check():
    directory=ROOT/'lean'
    lake=shutil.which('lake') or str(Path.home()/'.elan'/'bin'/('lake.exe' if os.name=='nt' else 'lake'))
    env = os.environ.copy()
    if os.name == 'nt' and (git := shutil.which('git')):
        # Lake reads verbose tar output as UTF-8, including localized month names.
        git_tools = Path(git).resolve().parent.parent / 'usr' / 'bin'
        if (git_tools / 'tar.exe').is_file() and (git_tools / 'gzip.exe').is_file():
            env['PATH'] = str(git_tools) + os.pathsep + env['PATH']
            env['LC_ALL'] = 'C'
    run([lake,'exe','cache','get'],cwd=directory,env=env)
    run([lake,'--wfail','build'],cwd=directory,env=env)
    files=[f for f in directory.glob('*.lean') if f.name!='AxiomAudit.lean']
    declarations=set()
    for f in files:
        text=f.read_text(encoding='utf-8-sig')
        assert not re.search(r'\b(sorry|admit|native_decide|axiom)\b',text)
        declarations.update(re.findall(r'^theorem (\w+)',text,re.M))
    output=subprocess.check_output([lake,'env','lean','AxiomAudit.lean'],cwd=directory,env=env,text=True,encoding='utf8')
    print(output,flush=True)
    audited=set()
    for name,axioms in re.findall(r"'SpinAdaptedCC\.(\w+)' depends on axioms: \[([^\]]*)\]",output):
        assert set(re.findall(r'[\w.]+',axioms)) <= {'propext','Classical.choice','Quot.sound'}
        audited.add(name)
    audited.update(re.findall(r"'SpinAdaptedCC\.(\w+)' does not depend on any axioms",output))
    assert audited==declarations,(audited^declarations)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only',choices=['python','julia','lean'])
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
        for script in ['dimension_audit.py','m4_elimination.py','check_geometry.py','conic.py','ccs_chern.py','ccs_dense.py','ranks.py']:
            run([sys.executable,'scripts/'+script]+(['--check'] if script=='ranks.py' else []))
    if args.only in (None,'julia'):
        julia=shutil.which('julia') or 'julia'
        cli=[julia,'--startup-file=no','--project=.',f'--threads={args.threads}']
        run([*cli,'-e','using Pkg; Pkg.instantiate()'])
        run([*cli,'experiments/lifted.jl','4'])
        if args.m4_only:return
        run([*cli,'experiments/lifted.jl','5'])
        run([*cli,'experiments/ccs_physical.jl','2,4','2,5','2,6','3,6'])
        for case in ['2,4','2,5','2,6']:
            run([*cli,'experiments/ccs_dense.jl',case])
    if args.only in (None,'lean'):lean_check()

if __name__=='__main__':main()
