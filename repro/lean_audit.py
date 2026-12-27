"""Fresh compilation and kernel replay, Lean 4.37.1. No external dependencies."""
import os,sys,re,shutil,tempfile,subprocess as sp
from pathlib import Path
from hashlib import sha256
def run(root):
    tools=root/'bin'
    seed=Path(__file__).resolve().parent/'formal'
    with tempfile.TemporaryDirectory() as t:
        target=Path(t)
        env=dict(os.environ,LEAN_NUM_THREADS='1',LEAN_SYSROOT=str(root),LEAN_PATH=t,
                 PATH=str(tools)+os.pathsep+os.environ.get('PATH',''))
        def check(*cmd):
            res=sp.run(cmd,cwd=t,env=env,text=True,capture_output=True,timeout=180)
            report=res.stdout+res.stderr
            if report.strip(): print(report.strip(),flush=True)
            if res.returncode or re.search('sorryAx|PANIC at|warning:|error:|failed to replay',report):
                raise RuntimeError('compilation or replay failed')
            return report
        modules=['OrderKernels','BlockSlide','Exchange']
        assert 'version 4.37.1,' in check(tools/'lean','--version')
        for name in modules+['Contracts']:
            f=seed/(name+'.lean')
            shutil.copyfile(f,target/f.name)
            s=f.read_text()
            assert not re.search(r'\b(?:unsafe|partial|native_decide|sorry|admit|axiom|run_tac|extern)\b',s)
            if name in modules: assert s.startswith('import Std\n') and '\nimport ' not in s
            print(f.name,sha256(f.read_bytes()).hexdigest())
            log=check(tools/'lean','-o',name+'.olean',f.name)
        expected=set(re.findall(r'^#print axioms (\w+\.\w+)$',s,re.M))
        found={}
        for nm,ax in re.findall(r"'(\w+\.\w+)' depends on axioms: \[([^\]]*)\]",log):
            found[nm]=set(ax.replace(' ','').split(','))
        for nm in re.findall(r"'(\w+\.\w+)' does not depend on any axioms",log):found[nm]=set()
        assert len(expected)==16 and set(found)==expected
        assert all(names<={'Classical.choice','propext','Quot.sound'}for names in found.values())
        for name in modules:
            result=check(tools/'leanchecker','--fresh','--verbose',name)
            assert 'replaying '+name+' with --fresh' in result
        print('PASS sixteen signatures and axiom inventories. Three modules replayed.')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('python3 -B lean_audit.py SDK_ROOT')
    run(Path(sys.argv[1]).resolve(strict=True))
