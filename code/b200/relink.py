"""Build the validation-only ECP precision switch with the CUDA 13 CP2K flags."""

from pathlib import Path
import subprocess
import shlex
import hashlib

root = Path.cwd()
d = root
build = (d / "build").resolve()
source = (root / "source/src/pseudopotentials/semilocal_ecp_gpu.cu").resolve()
if hashlib.sha256(source.read_bytes()).hexdigest() != (
    "da39a9094cfd078b39a3e7361d0093daf7eae951ac989cd485947d44ad3fee96"
):
    raise ValueError("Check CP2K revision and patch")
orig = source.read_text()


def substitute(s, old, new):
    if s.count(old) != 1:
        raise ValueError(old)
    return s.replace(old, new)


s = substitute(
    orig,
    "  cudaStream_t stream;",
    """
  const char *mode=std::getenv("ECP_MODE");
  bool strided=false;
  unsigned int builders=0, responses=0, batches=0;
  cudaStream_t stream;""",
)
s = substitute(
    s,
    "check(cublasSetStream(handle, stream));",
    r"""
    check(cublasSetStream(handle,stream));
    if(!mode) abort();
    strided=!strcmp(mode,"batch") || !strcmp(mode,"batch56");
    const bool emulate=!strcmp(mode,"bits56") || !strcmp(mode,"batch56");
    if(!strided && !emulate && strcmp(mode,"fp64") && strcmp(mode,"tf32x3")) abort();
    int bits=0,version=0;
    check(cublasGetVersion(handle,&version));
    if(emulate){
      check(cublasSetMathMode(handle,CUBLAS_FP64_EMULATED_FIXEDPOINT_MATH));
      check(cublasSetEmulationStrategy(handle,CUBLAS_EMULATION_STRATEGY_EAGER));
      check(cublasSetFixedPointEmulationMantissaControl(handle,CUDA_EMULATION_MANTISSA_CONTROL_FIXED));
      check(cublasSetFixedPointEmulationMaxMantissaBitCount(handle,56));
      check(cublasGetFixedPointEmulationMaxMantissaBitCount(handle,&bits));
      if(bits!=56)abort();
    }else{
      check(cublasSetMathMode(handle,CUBLAS_DEFAULT_MATH));
    }
    fprintf(stderr,"ECP_MODE %s %d cuBLAS %d\n",mode,bits,version);""",
)
s = substitute(
    s,
    "  void clear() {",
    r"""  void clear() {
    if(builders+responses)
      fprintf(stderr,"ECP_COUNT %u %u %u\n",builders,responses,batches);
    builders=responses=batches=0;""",
)
s = substitute(
    s, "#include <cuda.h>", "#include <cuda.h>\n#include <nvtx3/nvToolsExt.h>"
)
s = substitute(
    s,
    "void products(",
    Path(__file__).with_name("tf32x3.inc").read_text() + "\nvoid products(",
)
s = substitute(
    s,
    "  if (count == 1) {",
    r"""  if(forces) work.responses+=count;
  else work.builders+=count;
  work.batches++;
  if(std::getenv("ECP_TRACE"))
    fprintf(stderr,"ECP_SHAPE %d %d %d %d\n",n,k,count,forces);
  if(std::getenv("ECP_TRACE")) nvtxRangePushA("ECP products");
  if(!strcmp(work.mode,"tf32x3")) {
    for(int i=0;i<count;++i) {
      auto pi=p+i*stride;
      auto wi=wp+i*nk;
      tf_product(work,true,k,k,n,pi,wi,v+i*kk,true);
      if(forces)
        tf_product(work,false,n,k,k,wi,density+i*kk,pi,true);
    }
  } else if (!work.strided || count==1) {
    for(int i=0;i<count;++i) {
      auto pi=p+i*stride;
      auto wi=wp+i*nk;
      check(cublasDgemm(work.handle,CUBLAS_OP_T,CUBLAS_OP_N,k,k,n,&one,pi,n,wi,n,&zero,v+i*kk,k));
      if(forces)
        check(cublasDgemm(work.handle,CUBLAS_OP_N,CUBLAS_OP_N,n,k,k,&one,wi,n,density+i*kk,k,&zero,pi,n));
    }
  } else if (count == 1) {""",
)
a = s.index("  } else if (count == 1) {")
b = s.index("  } else {", a)
s = s[:a] + s[b:]
s = substitute(
    s,
    "  // Projection values are dead",
    '  if(std::getenv("ECP_TRACE")) nvtxRangePop();\n  // Projection values are dead',
)
out = d / "compare"
out.mkdir()
cu = out / "precision.cu"
cu.write_text(s)

lines = subprocess.check_output(
    ["ninja", "-t", "commands", "bin/cp2k.psmp"], cwd=build, text=True
).splitlines()
(cmd,) = [
    line for line in lines if "nvcc " in line and "-c " in line and str(source) in line
]
args = shlex.split(cmd)
obj = out / "precision.o"
args[args.index("-o") + 1] = str(obj)
args[args.index(str(source))] = str(cu)
args.insert(1, "-I" + str(source.parent))
if "-MF" in args:
    args[args.index("-MF") + 1] = str(out / "precision.d")
subprocess.run(args, cwd=build, check=True)
args = [x for x in shlex.split(lines[-1])[2:-2] if "--dependency-file=" not in x]
args[args.index("bin/cp2k.psmp")] = str(out / "cp2k.psmp")
args.insert(args.index("lib/libcp2k.a"), str(obj))
subprocess.run(args, cwd=build, check=True)
