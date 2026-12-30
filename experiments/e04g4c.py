"""Local-only compiler trials. Only the candidate RHS sees experimental flags."""

import ctypes as ct
import platform
import re
import subprocess
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from e04g3_bench import ROOT, digest, read, run, save
from e04g3_solver import Trial
from e04g4b_native import Kernel, specialise

D = ROOT / "runs/e04g4c"
CACHE = ROOT / "runs/e04g4a/full"
HERE = Path(__file__).parent
STRICT = ["-O2", "-fno-fast-math", "-ffp-contract=off"]
O3 = ["-O3", *STRICT[1:]]
ARM = platform.system() == "Darwin" and platform.machine() == "arm64"
FLAGS = {
    "strict": STRICT,
    "scalar": [*STRICT, "-fno-vectorize", "-fno-slp-vectorize"],
    "o3": O3,
    "unroll": [*O3, "-funroll-loops"],
    "standard": ["-O3", "-fno-fast-math", "-ffp-contract=on"],
    "contract": ["-O3", "-fno-fast-math", "-ffp-contract=fast"],
    "select": [*O3, "-fno-math-errno", "-fno-signed-zeros", "-freciprocal-math"],
    "assoc": [*O3, "-fno-signed-zeros", "-fno-trapping-math", "-fassociative-math"],
    "fast": ["-O3", "-ffast-math"],
    "branch": O3,
    "fused": O3,
    "inverse": O3,
    "observer": O3,
}
if ARM:
    FLAGS.update(
        native=[*O3, "-mcpu=native"],
        m1=[*O3, "-mcpu=apple-m1"],
        neon=O3,
        stream=O3,
        cached=O3,
        quick=O3,
        pairs=O3,
        narrow=O3,
        nr1=O3,
        nr2=O3,
        nr3=O3,
    )
# Non-strict whole-unit flags cannot be trusted with physical bins.
SEPARATE = {"standard", "contract", "select", "assoc", "fast"}
SIMD = {"stream", "cached", "quick", "neon", "pairs", "narrow", "nr1", "nr2", "nr3"}


def output(*args):
    return subprocess.check_output(args, stderr=subprocess.STDOUT, text=True)


def host():
    return dict(
        cpu=output("sysctl", "-n", "machdep.cpu.brand_string").strip()
        if platform.system() == "Darwin"
        else platform.machine(),
        system=platform.platform(),
        arch=platform.machine(),
        cc=output("cc", "--version"),
    )


def sources(name):
    if name not in FLAGS:
        raise ValueError("Unsupported build")
    code, account = specialise("wide").split("/* Match the two")
    account = "#include <math.h>\n#include <stdint.h>\n/* Match the two" + account
    if name == "observer" or name in SIMD:
        account = account.replace(
            "double *sums, double *work", "double *restrict sums, double *restrict work"
        )
        account = account.replace(
            "    for (int64_t i=0;i<n;i++) {",
            "    #ifdef __clang__\n    #pragma clang loop vectorize(enable)\n    #endif\n    for (int64_t i=0;i<n;i++) {",
        )
    if name in SIMD:
        code = (
            "#define NARROW "
            + str(int(name in {"narrow", "quick"}))
            + "\n#define NEWTON "
            + (name[-1] if name.startswith("nr") else "0")
            + '\n#include "e04g4c_simd.h"\n'
            + code
        )
        i, j = code.index("        sx[i]="), code.index("        rate[i]=")
        code = (
            code[:i]
            + "        slopes(t[i],t[west[i]],t[east[i]],t[north[i]],t[south[i]],slope_x[i],slope_y[i],sx+i,sy+i);\n"
            + code[j:]
        )
        if name in {"pairs", "stream", "cached", "quick"}:
            if name != "pairs":
                i = code.index("    for (int64_t f=0;f<faces;f++) if(right")
                j = code.index("    for (int64_t i=0;i<n;i++) rate", i)
                code = (
                    code[:i]
                    + """
    for (int64_t f=0;f<faces;f++) {
        int64_t r=right[f];
        if (r<0) continue;
        if (f+1<faces && right[f+1]==r+1) {
            float64x2_t d=vld1q_f64(q+f)-vld1q_f64(t+r);
            vst1q_f64(rate+r,vld1q_f64(rate+r)+vld1q_f64(flux+f)*d);
            ++f;
        } else rate[r]+=flux[f]*(q[f]-t[r]);
    }
"""
                    + code[j:]
                )
            code = code.replace(
                "        if (l>=0 && r>=0) {",
                """        if (f+1<faces && f+1!=split && l>=0 && r>=0 && l+1<n && r+1<n &&
            left[f+1]==l+1 && right[f+1]==r+1) {
            pair_faces(f,l,r,n,t,f<split?sx:sy,flux,q,bins,rate);
            f++;
            continue;
        }
        if (l>=0 && r>=0) {""",
            )
    if name == "branch":
        code = code.replace("a*b>0.0", "((a>0 && b>0) || (a<0 && b<0))")
    if name == "fused":
        code = code.replace(
            "rate[l]+=-flux[f]*(q[f]-t[l]);", "rate[l]=fma(-flux[f],q[f]-t[l],rate[l]);"
        ).replace(
            "rate[right[f]]+=flux[f]*(q[f]-t[right[f]]);",
            "rate[right[f]]=fma(flux[f],q[f]-t[right[f]],rate[right[f]]);",
        )
    if name in {"inverse", "cached", "quick"}:
        code = code.replace("rate[i]/=volume[i]", "rate[i]*=volume[i]")
    if name.startswith("nr"):
        code = code.replace(
            "for (int64_t i=0;i<n;i++) rate[i]/=volume[i];",
            "approximate(n,rate,volume);",
        )
    if name in SEPARATE:
        code = code.replace("if (bins)", "if (0)")
    code += """
double limiter(double a,double b) { return mc(a,b); }
double axpy(double x,double y,double z) { return x*y+z; }
double fused_test(double x,double y,double z) { return fma(x,y,z); }
int finite_test(double v) { return isfinite(v); }
double sum_test(long n,const double *v) {
    double sum=0;
    for(long i=0;i<n;i++) sum+=v[i];
    return sum;
}
"""
    return code, account


def build(folder, name):
    folder.mkdir()
    flags = FLAGS[name]
    rhs, ledger = sources(name)
    (folder / "rhs.c").write_text(rhs)
    (folder / "account.c").write_text(ledger)
    timer = perf_counter()
    for part, opts in (("rhs", flags), ("account", STRICT)):
        cmd = ["cc", "-fPIC", *opts, "-I", str(HERE.resolve())]
        src = str(folder / (part + ".c"))
        (folder / (part + ".driver")).write_text(output(*cmd, "-###", "-c", src))
        remarks = output(
            *cmd,
            "-Rpass=loop-vectorize",
            "-Rpass-missed=loop-vectorize",
            "-Rpass-analysis=loop-vectorize",
            "-c",
            src,
            "-o",
            str(folder / (part + ".o")),
        )
        (folder / (part + ".remarks")).write_text(remarks)
    lib = folder / "wide.so"
    link = [
        "cc",
        "-dynamiclib" if platform.system() == "Darwin" else "-shared",
        str(folder / "rhs.o"),
        str(folder / "account.o"),
        "-lm",
        "-o",
        str(lib),
    ]
    subprocess.run(link, check=True)
    seconds = perf_counter() - timer
    if ARM:
        (folder / "linked").write_text(output("otool", "-L", str(lib)))
        asm = output("otool", "-tvV", str(lib))
    else:
        asm = output("objdump", "-d", str(lib))
    (folder / "disassembly").write_text(asm)
    counts = {}
    for symbol in ("muscl_rhs", "muscl_account", "sum_test"):
        body = (
            re.split(r"^_\w+:$", asm.split("_" + symbol + ":")[-1], flags=re.M)[0]
            if ARM
            else ""
        )
        counts[symbol] = {
            k: len(re.findall(r"\b" + k + r"\b", body))
            for k in (
                "fmul",
                "fmla",
                "fmadd",
                "fmsub",
                "fdiv",
                "frecpe",
                "frecps",
                "fminnm",
                "fmin",
                "fcvtl",
                "fcvtn",
                "bl",
            )
        }
        counts[symbol]["vector_fp"] = len(re.findall(r"\bf\w+\.(?:2d|2s|4s)\b", body))
    return dict(
        flags=flags,
        seconds=seconds,
        bytes=lib.stat().st_size,
        instructions=counts,
        files={p.name: digest(p) for p in folder.iterdir()},
    )


def compile_all(folder):
    folder.mkdir(exist_ok=True, parents=True)
    guard = folder / "guard.so"
    if guard.exists():
        raise FileExistsError(guard)
    subprocess.run(
        [
            "cc",
            *STRICT,
            "-fPIC",
            "-dynamiclib" if platform.system() == "Darwin" else "-shared",
            str(HERE / "e04g4c_guard.c"),
            "-o",
            str(guard),
        ],
        check=True,
    )
    builds = {}
    for name in FLAGS:
        builds[name] = build(folder / name, name)
        print(name, builds[name]["seconds"], flush=True)
    save(
        folder / "build.json",
        dict(
            host=host(),
            guard=digest(guard),
            builds=builds,
            header=digest(HERE / "e04g4c_simd.h"),
        ),
    )


def guard(folder):
    record = read(folder / "build.json")
    if (
        record["host"] != host()
        or digest(folder / "guard.so") != record["guard"]
        or digest(HERE / "e04g4c_simd.h") != record["header"]
    ):
        raise ValueError("Incompatible compiler host or changed strict guard")
    lib = ct.CDLL(str(folder / "guard.so"))
    lib.environment.restype = ct.c_uint64
    lib.gradual.argtypes = [ct.c_double]
    lib.gradual.restype = ct.c_double
    lib.invalid.argtypes = [ct.c_int64] * 3 + [
        np.ctypeslib.ndpointer(dtype="f8", ndim=1, flags="C_CONTIGUOUS,ALIGNED")
    ] * 5
    return lib


def environment(lib):
    return lib.environment(), lib.gradual(np.finfo(float).tiny)


class Candidate(Kernel):
    def __init__(self, folder, name, base, strict):
        record = read(folder / "build.json")["builds"][name]
        if (
            name not in FLAGS
            or record["flags"] != FLAGS[name]
            or any(digest(folder / name / k) != v for k, v in record["files"].items())
        ):
            raise ValueError("Incompatible or modified kernel")
        self.name = name
        self.strict = strict
        self.fp = environment(strict)
        if self.fp[0] or self.fp[1] != float.fromhex("0x0.8p-1022"):
            raise RuntimeError("Nonstandard floating-point environment")
        super().__init__(folder / name, "wide", base)
        self.check()

    def check(self):
        if environment(self.strict) != self.fp:
            raise RuntimeError("Changed floating-point mode")

    def install(self, g):
        g.verify_transport({})
        if not (
            np.isfinite(g.flux).all()
            and np.isfinite(g.volume).all()
            and (g.volume > 0).all()
        ):
            raise ValueError("Invalid coefficients")
        if self.name in {"inverse", "cached", "quick"}:
            self.volume = g.volume
            self.inverse = 1.0 / g.volume
            if not np.isfinite(self.inverse).all():
                raise ValueError("Invalid reciprocal")
        g.kernel = self

    def __call__(self, n, faces, *args, bins, east_count):
        if self.name in {"inverse", "cached", "quick"}:
            if args[1] is not self.volume:
                raise ValueError("Stale volume")
            args = (args[0], self.inverse, *args[2:])
        super().__call__(n, faces, *args, bins=bins, east_count=east_count)
        if self.strict.invalid(self.name not in SEPARATE, n, faces, *args[-4:], bins):
            raise FloatingPointError("Nonfinite native result")

    def accumulate(self, *args, binned):
        if self.name not in SEPARATE:
            return super().accumulate(*args, binned=binned)
        from ssta_model.core.advection_acceleration import _buffers

        n, m, o = map(len, (args[0], args[2], args[6]))
        _buffers(args, (n, n) + (m,) * 4 + (o,) * 3 + (6 * n, 5 * n), 2)
        if self.account(n, m, o, *args, 0):
            raise ValueError("Invalid independent bins")


class Experiment:
    directory = D
    cache = CACHE

    def __init__(self, name):
        self.name = name

    def identity(self):
        folder = D / "matrix"
        self.strict = guard(folder)
        files = [
            HERE / k
            for k in (
                "e04g3_bench.py",
                "e04g3_solver.py",
                "e04g4b_native.py",
                "e04g4c.py",
                "e04g4c_guard.c",
                "e04g4c_simd.h",
            )
        ]
        files.append(folder / "build.json")
        return dict(
            precision=dict(
                transport=self.name, thermal="ref", fp=list(environment(self.strict))
            ),
            artifacts={p.name: digest(p) for p in files},
        )

    def trial(self, r):
        if not r.control and self.name != "ref":
            Candidate(D / "matrix", self.name, r.grid.kernel, self.strict).install(
                r.grid
            )
        return Trial(r, "ref", None)


if __name__ == "__main__":
    if sys.argv[1] == "build":
        compile_all(D / "matrix")
    else:
        _, name, tag, months, *prior = sys.argv
        experiment = Experiment(name)
        run(name, tag, int(months), *prior, experiment=experiment)
        if environment(experiment.strict) != (0, float.fromhex("0x0.8p-1022")):
            raise RuntimeError("Changed floating-point mode")
