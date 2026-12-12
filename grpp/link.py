"""Link the operator comparison separately from the production binary."""
from pathlib import Path
import shlex
import subprocess as sp
import sys

build=Path(sys.argv[1]).resolve()
source=Path(sys.argv[2]).resolve()
out=Path(__file__).resolve().parent
target='bin/semilocal_ecp_reference'
cmds=sp.check_output(['ninja','-t','commands',target],cwd=build,text=True).splitlines()
args=[x for x in shlex.split(cmds[-1])[2:-2] if '--dependency-file=' not in x]
args[args.index(target)]=str(out/'compare')
obj=next(i for i,a in enumerate(args) if a.endswith('semilocal_ecp_reference.F.o'))
args[obj:obj+1]=[str(out/(x+'.o')) for x in ['compare','wrapper','rpp']]
for code,dest in [('compare.c','wrapper.o'),('rpp.c','rpp.o')]:
    sp.run(['gcc','-O2','-I'+str(source/'src/grpp'),'-c',code,'-o',dest],cwd=out,check=True)
fc=next(shlex.split(x)[0] for x in cmds if ' -c ' in x and x.endswith('/semilocal_ecp_reference.F.o'))
line=next(shlex.split(x) for x in cmds if ' -c ' in x and x.endswith('/semilocal_ecp_reference.F.o'))
inc=[a for a in line if a.startswith('-I') or a.startswith('-fdefault-')]
sp.run([fc,*inc,'-I'+str(build/'src/mod_files'),'-O1','-ffree-form','-ffree-line-length-none','-fcheck=bounds,pointer,mem','-c',str(out/'compare.F'),'-o',str(out/'compare.o')],cwd=build,check=True)
sp.run(args,cwd=build,check=True)
