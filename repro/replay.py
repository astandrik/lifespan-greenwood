"""Reproduce and compare the preprint materials without network access."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

CODE=Path(__file__).resolve().parent
BASE=CODE.parent
RESULTS=BASE/'validation'
PAPER=BASE/'article'
FILES=('constant.csv','ratios.csv','words.csv','three.csv','loss_dates.csv')
TABLES=('contrasts.tex','orders.tex','summaryrows.tex','widths.tex','plate_stats.json')

def require(ok,message):
    if not ok:
        raise AssertionError(message)

def same(a,b):
    require(a.read_bytes()==b.read_bytes(),'mismatch: '+a.name)

def run(cmd,cwd,env):
    proc=subprocess.run(cmd,cwd=cwd,env=env,capture_output=True,text=True,timeout=900)
    if proc.returncode:
        raise RuntimeError(str(cmd[1:3])+'\n'+proc.stdout[-900:]+'\n'+proc.stderr[-1200:])
    return proc.stdout

def sanity_checks(py):
    def cli(args):return json.loads(py('capbounds',*args.split()))
    assert cli('3 1 5/4 3 --variance 1/6')['interval']=='(3/4, 11/6]'
    assert cli('3 1 1 4 --mean-high 11/10 --variance 1/8 --error-high 1/4')['interval']=='(1/2, 31/15]'
    assert cli('4 1 1 1 --se 1/4 --mean-high 11/10 --error-high 1/2')['interval']=='(1/4, 83/80 - sqrt(219/12800)]'
    assert cli('4 1 1 1 --variance 2/9')['upper_included'] is False
    assert cli('2 1 1 1 --variance 1/8')['interval']=='[3/4, 3/4]'
    assert cli('2 1 1 1 --variance 1/8 --extension')['interval']=='(1/2, 3/4]'
    assert cli('1 1 0 3 --variance 0')['interval']=='(0, 3]'
    assert cli('1 0 0 3 --variance 0')['interval']=='[0, 0]'
    assert cli('3 2 1 1/3 --variance 2/9 --follow-up')['can_reach_cap'] is False
    assert cli('3 2 1 1 --variance 1/8 --error-high 1/4 --follow-up')['sup_Q']=='3/2'
    assert cli('2 1 1 1 --variance 1/8 --observed-total 3/2')['compatible_with_complete_followup']
    assert cli('1000000000000 7 1 1 --variance 7/8 --upper-only')['upper_included'] is False

def preflight():
    """Check the reference files before running the numerical tests."""
    checks=['constant','histories','crosscheck','examples','runcheck','checkdata',
            'second_order','horizon_test','boundary_test','box_vertices']
    data=[name+'.json' for name in checks]+list(FILES)+[
        'runs_extended.json','plates.csv','summary.json','masking.csv','masking.json',
        'selection.json','calendar.json','follow_curve.csv','conditional_q.json','lean.txt']
    required=[RESULTS/f for f in data]+[PAPER/'tables'/f for f in (*TABLES,'maskedrows.tex')]
    required+=[PAPER/'figs'/(f+ext) for f in ('changes','factor','plates','followup') for ext in ('.pdf','.svg')]
    missing=[p.relative_to(BASE).as_posix() for p in required if not p.is_file() or not p.stat().st_size]
    if missing:raise SystemExit('Missing reference files: '+', '.join(missing))
    print('PASS preflight reference files',len(required),flush=True)

def replay(args,tmp):
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',
             MPLBACKEND='Agg',MPLCONFIGDIR=str(tmp/'mpl'),SOURCE_DATE_EPOCH='1798308000',
             OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def py(name,*params):
        return run([sys.executable,'-SB',CODE/(name+'.py'),*params],tmp,env)
    print('Python',sys.version.split()[0],flush=True)
    sanity_checks(py)
    for arg in ('2 0 1 1 --variance 1','3 1 1 1 --se -1','3 1 1 1 --variance 1/0',
                '4 2 1 1 --variance 2/3','3 1 1 1 --variance 0 --limit 2'):
        status=subprocess.run([sys.executable,'-SB',CODE/'capbounds.py',*arg.split()],
                              cwd=tmp,env=env,text=True,capture_output=True,timeout=15)
        assert status.returncode==2 and 'error:' in status.stderr and 'Traceback' not in status.stderr
    print('PASS CLI, 12 positive and 5 negative checks',flush=True)
    for name in ('constant','histories','crosscheck','examples','runcheck','checkdata','second_order','horizon_test','boundary_test','box_vertices'):
        output=json.loads(py(name,*([tmp] if name=='examples' else [])))
        assert output==json.loads((RESULTS/(name+'.json')).read_text()),name
        print('PASS',name,output,flush=True)
    for name in FILES:same(tmp/name,RESULTS/name)
    if args.extended:
        long=json.loads(py('runcheck','--extended'))
        assert long==json.loads((RESULTS/'runs_extended.json').read_text())
        print('PASS extended pooling comparison',long,flush=True)
    for attr,out,runner in [('citp','plates.csv','plates'),('source','summary.json','summary_rows')]:
        path=getattr(args,attr)
        if path:
            py(runner,path.resolve(strict=True),tmp/out)
            same(tmp/out,RESULTS/out)
            print('PASS source',out,flush=True)
        else:
            (tmp/out).write_bytes((RESULTS/out).read_bytes())
            print('Using bundled aggregates',out,flush=True)
    if args.manual:
        py('masking',args.citp.resolve(),args.manual.resolve(),tmp)
        for name in ('masking.csv','masking.json','selection.json'):same(tmp/name,RESULTS/name)
        calendar=json.loads(py('calendar_check',args.citp.resolve(),args.manual.resolve()))
        assert calendar==json.loads((RESULTS/'calendar.json').read_text())
        print('PASS original manual dataset, artificial loss and calendar sensitivity',flush=True)
    else:
        for name in ('masking.csv','masking.json','selection.json'):(tmp/name).write_bytes((RESULTS/name).read_bytes())
        print('Using bundled masking results',flush=True)
    if args.rscript and args.manual:
        print(run([args.rscript,'--vanilla',CODE/'withheld.R',args.citp.resolve(),args.manual.resolve(),tmp/'masking.csv'],tmp,env),flush=True)
    if args.rscript:
        print(run([args.rscript,'--vanilla',CODE/'independent.R',args.citp.resolve(),tmp/'plates.csv'],tmp,env),flush=True)
    py('report_table',tmp,tmp)
    same(tmp/'maskedrows.tex',PAPER/'tables/maskedrows.tex')
    for name in ('follow_curve.csv','conditional_q.json'):same(tmp/name,RESULTS/name)
    py('tables',tmp,tmp)
    for name in TABLES:same(tmp/name,PAPER/'tables'/name)
    print('PASS five manuscript tables and statistics',flush=True)
    if args.sdk:
        replay_log=py('lean_audit',args.sdk.resolve(strict=True))
        assert 'PASS sixteen signatures' in replay_log
        for line in (RESULTS/'lean.txt').read_text().splitlines()[1:]:
            assert line in replay_log,line
        print(replay_log,flush=True)
    if args.figures:
        fig=tmp/'figs'
        fig.mkdir()
        run([args.figures,'-B',PAPER/'figs/draw.py',tmp,fig],tmp,env)
        for f in ('changes','factor','plates','followup'):
            for suffix in ('.pdf','.svg'):same(fig/(f+suffix),PAPER/'figs'/(f+suffix))
        print('PASS exact regeneration of all four PDF and SVG figures',flush=True)
    if args.tectonic:
        run([args.tectonic,'--untrusted','--only-cached','--keep-logs','-o',tmp,'paper.tex'],
            PAPER,dict(env,SOURCE_DATE_EPOCH='1798347840'))
        log=(tmp/'paper.log').read_text()
        assert not re.search(r'Overfull|Underfull|undefined|LaTeX Warning|multiply defined',log)
        built=(tmp/'paper.pdf').read_bytes()
        assert built.startswith(b'%PDF-') and '33 pages' in log
        print('Built paper SHA256',hashlib.sha256(built).hexdigest(),flush=True)
        print('PASS cached TeX build',next(t for t in log.splitlines()if 'Output written on' in t),flush=True)
    print('PASS all selected checks',flush=True)

def verify_manifest(root):
    manifest=root/'MANIFEST.sha256'
    if not manifest.is_file():
        raise ValueError('missing MANIFEST.sha256')
    seen=set()
    for text in manifest.read_text().splitlines():
        digest,relative=text.split('  ',1)
        target=(root/relative).resolve(strict=True)
        require(target.is_relative_to(root) and target not in seen and target.is_file(),relative)
        seen.add(target)
        require(hashlib.sha256(target.read_bytes()).hexdigest()==digest,relative)
    require(len(seen)>0,'empty manifest')
    print('PASS checksums',len(seen),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions must be enabled')
    if sys.version_info<(3,9):raise SystemExit('Python 3.9 or newer required')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',action='store_true',help='also check all files in MANIFEST.sha256')
    parser.add_argument('--extended',action='store_true',help='also compare all words through N=12')
    parser.add_argument('--citp',type=Path,help='original CITP plate-level CSV')
    parser.add_argument('--manual',type=Path,help='manual baseline CSV, together with --citp')
    parser.add_argument('--source',type=Path,help='original Supplementary Table 1 DOCX')
    parser.add_argument('--rscript',help='Rscript executable for independent R check, requires --citp')
    parser.add_argument('--sdk',type=Path,help='unmodified Lean 4.37.1 SDK root')
    parser.add_argument('--figures',help='Python executable with the same plotting stack and fonts')
    parser.add_argument('--tectonic',help='Tectonic executable with a populated cache')
    requested=parser.parse_args()
    if requested.manual and not requested.citp:parser.error('--manual requires --citp')
    if requested.rscript and not requested.citp:parser.error('--rscript requires --citp')
    preflight()
    if requested.manifest:verify_manifest(BASE)
    with tempfile.TemporaryDirectory() as out:replay(requested,Path(out))
