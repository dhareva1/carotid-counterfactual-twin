"""S4: axisymmetric stenosis CFD cases for OpenFOAM (RANS k-omega SST or laminar), run in Docker.

Geometry. Straight rigid tube of diameter D with a smooth cosine stenosis of NASCET diameter reduction
s and length Ls, centred at x_c:
    R(x) = R0 - (R0 - Rt) (1 + cos(2 pi (x - x_c) / Ls)) / 2   for |x - x_c| < Ls / 2,   Rt = R0 (1 - s).
Domain: 5 D upstream, the stenosis, 25 D downstream (jet and pressure recovery).

Mesh. Axisymmetric wedge (5 degrees, one cell thick) from blockMesh: four axial blocks (upstream,
stenosis, near wake 8 D, far wake), radial grading towards the wall, then every point is scaled
radially by R(x)/R0 (as hemocouple.foam.apply_stenosis does for the 3D O-grid).

Flow. Steady (simpleFoam) with a Poiseuille inlet profile (fixedProfile), outlet p = 0. RANS uses
k-omega SST with low-Re wall treatment (first cell y+ < 1 is checked, not assumed); 'laminar' is the
cross-check where the flow is laminar. Blood is Newtonian (mu from the S2 viscosity, default 3.5 mPa s).

Outputs (from the written fields): area-averaged static pressure per axial station, flux, peak
axial velocity (the CFD counterpart of Doppler-free PSV), maximum wall y+, and the stenosis pressure
loss in two forms (see `pressure_loss`).
"""
from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

FOAM_IMAGE = "opencfd/openfoam-run:2412"
DOCKER = next((str(d) for d in (shutil.which("docker"), Path.home() / ".docker" / "bin" / "docker")
               if d and Path(d).exists()), "docker")      # Docker Desktop CLI is often not on PATH on macOS
FOAM_BASHRC = "/usr/lib/openfoam/openfoam2412/etc/bashrc"
WEDGE_DEG = 5.0

HEADER = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""


class DockerFoam:
    """Long-lived OpenFOAM container with `root` bind-mounted at the same path (pattern from hemocouple)."""

    def __init__(self, root: Path, name: str = "carotwin-foam", image: str = FOAM_IMAGE):
        self.root, self.name, self.image = Path(root).resolve(), name, image

    def start(self) -> "DockerFoam":
        running = subprocess.run([DOCKER, "ps", "-q", "-f", f"name=^{self.name}$"],
                                 capture_output=True, text=True, check=True).stdout.strip()
        if not running:
            subprocess.run([DOCKER, "rm", "-f", self.name], capture_output=True)
            subprocess.run([DOCKER, "run", "-d", "--name", self.name, "--entrypoint", "sleep",
                            "-v", f"{self.root}:{self.root}", self.image, "infinity"], check=True, capture_output=True)
        return self

    def stop(self) -> None:
        subprocess.run([DOCKER, "rm", "-f", self.name], capture_output=True)

    def run(self, case: Path, command: str, log: str | None = None, check: bool = True) -> subprocess.CompletedProcess:
        redirect = f" > {log} 2>&1" if log else ""
        script = f"source {FOAM_BASHRC} >/dev/null 2>&1; cd {Path(case).resolve()} && {command}{redirect}"
        proc = subprocess.run([DOCKER, "exec", self.name, "bash", "-c", script], capture_output=True, text=True)
        if check and proc.returncode != 0:
            tail = (Path(case) / log).read_text()[-3000:] if log and (Path(case) / log).exists() else ""
            raise RuntimeError(f"OpenFOAM command failed: {command}\n{proc.stderr[-2000:]}\n{tail}")
        return proc


@dataclass(frozen=True)
class StenosisCase:
    diameter: float = 5.2e-3          # m, ICA (Krejza et al. 2006: 4.66-5.11 mm)
    nascet: float = 0.7               # diameter reduction 1 - d_t / D
    length_ratio: float = 2.0         # Ls / D
    re_d: float = 400.0               # upstream Reynolds number 4 Q / (pi D nu)
    model: str = "kOmegaSST"          # or "laminar"
    density: float = 1060.0
    viscosity: float = 3.5e-3
    refine: float = 1.0               # mesh refinement factor (GCI)
    up_d: float = 5.0
    near_d: float = 8.0
    far_d: float = 17.0

    @property
    def r0(self) -> float:
        return self.diameter / 2

    @property
    def rt(self) -> float:
        return self.r0 * (1 - self.nascet)

    @property
    def area_severity(self) -> float:
        return 1 - (1 - self.nascet) ** 2

    @property
    def ls(self) -> float:
        return self.length_ratio * self.diameter

    @property
    def nu(self) -> float:
        return self.viscosity / self.density

    @property
    def flow(self) -> float:
        """Volume flow (m3/s) of the full tube."""
        return self.re_d * math.pi * self.diameter * self.nu / 4

    @property
    def mean_velocity(self) -> float:
        return self.flow / (math.pi * self.r0 ** 2)

    @property
    def re_throat(self) -> float:
        return self.re_d / (1 - self.nascet)

    @property
    def x_start(self) -> float:
        return self.up_d * self.diameter

    @property
    def x_center(self) -> float:
        return self.x_start + self.ls / 2

    @property
    def x_end(self) -> float:
        return self.x_start + self.ls

    @property
    def length(self) -> float:
        return self.x_end + (self.near_d + self.far_d) * self.diameter

    def radius(self, x):
        x = np.asarray(x, dtype=float)
        inside = np.abs(x - self.x_center) < self.ls / 2
        dip = (self.r0 - self.rt) * 0.5 * (1 + np.cos(2 * np.pi * (x - self.x_center) / self.ls))
        return np.where(inside, self.r0 - dip, self.r0)

    def tag(self) -> str:
        return (f"s{self.nascet:.3f}_L{self.length_ratio:.2f}_Re{self.re_d:.0f}_{self.model}_f{self.refine:g}")


# ------------------------------------------------------------------------------------------- writers

def _graded(length: float, a: float, b: float) -> tuple[int, float]:
    """Cells and expansion ratio (last / first) for a block whose cell size goes from a to b."""
    if abs(b - a) < 1e-12 * a:
        return max(2, int(math.ceil(length / a))), 1.0
    n = max(2, int(math.ceil(length * math.log(b / a) / (b - a))))
    return n, b / a


def block_mesh_dict(c: StenosisCase, n_r: int = 40, wall_ratio: float = 0.08) -> str:
    """Four axial blocks (upstream, stenosis, near wake 8 D, far wake) with cell sizes
    D/10 -> D/60 | D/60 | D/60 -> D/20 | D/20 -> D/8, divided by the refinement factor;
    radial cells graded towards the wall (last / first = wall_ratio)."""
    f, D = c.refine, c.diameter
    xs = [0.0, c.x_start, c.x_end, c.x_end + c.near_d * D, c.length]
    ends = [(D / 10, D / 60), (D / 60, D / 60), (D / 60, D / 20), (D / 20, D / 8)]
    nx, grading = [], []
    for i, (a_, b_) in enumerate(ends):
        n, g = _graded(xs[i + 1] - xs[i], a_ / f, b_ / f)
        nx.append(n)
        grading.append(g)
    nr = max(4, int(round(n_r * f)))
    a = math.radians(WEDGE_DEG / 2)
    yc, zc = c.r0 * math.cos(a), c.r0 * math.sin(a)
    verts = []
    for x in xs:
        verts += [(x, 0.0, 0.0), (x, yc, -zc), (x, yc, zc)]
    vtxt = "\n".join(f"    ({x:.10g} {y:.10g} {z:.10g})" for x, y, z in verts)
    blocks, wall, front, back, axis = [], [], [], [], []
    for i in range(4):
        a0, b0, c0 = 3 * i, 3 * i + 1, 3 * i + 2
        a1, b1, c1 = 3 * i + 3, 3 * i + 4, 3 * i + 5
        # local axes: x1 axial (a0 -> a1), x2 radial (a0 -> b0), x3 across the wedge (b0 -> c0)
        blocks.append(f"    hex ({a0} {a1} {b1} {b0} {a0} {a1} {c1} {c0}) ({nx[i]} {nr} 1) "
                      f"simpleGrading ({grading[i]:.6g} {wall_ratio:.6g} 1)")
        front.append(f"({a0} {a1} {b1} {b0})")
        back.append(f"({a0} {a1} {c1} {c0})")
        wall.append(f"({b0} {c0} {c1} {b1})")
        axis.append(f"({a0} {a0} {a1} {a1})")
    inlet = ["(0 1 2 0)"]
    outlet = ["(12 12 14 13)"]

    def patch(name, kind, faces):
        return f"    {name}\n    {{\n        type {kind};\n        faces\n        (\n            " + \
            "\n            ".join(faces) + "\n        );\n    }"

    return HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
scale 1;
vertices
(
{vtxt}
);
blocks
(
{chr(10).join(blocks)}
);
edges ();
boundary
(
{patch("inlet", "patch", inlet)}
{patch("outlet", "patch", outlet)}
{patch("wall", "wall", wall)}
{patch("front", "wedge", front)}
{patch("back", "wedge", back)}
{patch("axis", "empty", axis)}
);
"""


def _poiseuille_table(c: StenosisCase, n: int = 60) -> str:
    r = np.linspace(0, c.r0 * 1.001, n)
    u = np.clip(2 * c.mean_velocity * (1 - (r / c.r0) ** 2), 0, None)
    return " ".join(f"({ri:.8g} ({ui:.8g} 0 0))" for ri, ui in zip(r, u))


def write_case(case: Path, c: StenosisCase, n_iter: int = 4000) -> None:
    case = Path(case)
    for d in ("0", "constant", "system"):
        (case / d).mkdir(parents=True, exist_ok=True)
    (case / "system" / "blockMeshDict").write_text(block_mesh_dict(c))
    rans = c.model != "laminar"
    funcs = """
functions
{
    yPlus { type yPlus; libs (fieldFunctionObjects); writeControl writeTime; }
    inletFlux { type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name inlet;
                operation sum; fields (phi); writeFields false; writeControl timeStep; writeInterval 50; log false; }
}
""" if rans else """
functions
{
    inletFlux { type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name inlet;
                operation sum; fields (phi); writeFields false; writeControl timeStep; writeInterval 50; log false; }
}
"""
    (case / "system" / "controlDict").write_text(HEADER.format(cls="dictionary", obj="controlDict") + f"""
application     simpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {n_iter};
deltaT          1;
writeControl    timeStep;
writeInterval   {n_iter};
purgeWrite      1;
writeFormat     ascii;
writePrecision  10;
timePrecision   8;
runTimeModifiable false;
{funcs}""")
    div_turb = """
    div(phi,k)      bounded Gauss linearUpwind grad(k);
    div(phi,omega)  bounded Gauss linearUpwind grad(omega);""" if rans else ""
    (case / "system" / "fvSchemes").write_text(HEADER.format(cls="dictionary", obj="fvSchemes") + f"""
ddtSchemes      {{ default steadyState; }}
gradSchemes     {{ default Gauss linear; grad(U) cellLimited Gauss linear 1; }}
divSchemes
{{
    default         none;
    div(phi,U)      bounded Gauss linearUpwindV grad(U);{div_turb}
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes   {{ default corrected; }}
wallDist        {{ method meshWave; }}
""")
    turb_solver = """
    "(k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-10;
        relTol          0.1;
    }""" if rans else ""
    (case / "system" / "fvSolution").write_text(HEADER.format(cls="dictionary", obj="fvSolution") + f"""
solvers
{{
    p {{ solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.05; }}
    U {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0.1; }}{turb_solver}
}}
SIMPLE
{{
    nNonOrthogonalCorrectors 0;
    consistent      yes;
    residualControl {{ p 1e-6; "(k|omega)" 1e-5; }}   // U is checked in run_case: Uz is meaningless in a wedge
}}
relaxationFactors {{ equations {{ U 0.7; ".*" 0.7; }} fields {{ p 0.3; }} }}
""")
    (case / "constant" / "transportProperties").write_text(HEADER.format(cls="dictionary", obj="transportProperties") + f"""
transportModel  Newtonian;
nu              {c.nu:.10g};
""")
    sim = f"RAS {{ RASModel {c.model}; turbulence on; printCoeffs on; }}" if rans else ""
    (case / "constant" / "turbulenceProperties").write_text(
        HEADER.format(cls="dictionary", obj="turbulenceProperties") +
        f"\nsimulationType {'RAS' if rans else 'laminar'};\n{sim}\n")

    wedge = "    front { type wedge; }\n    back { type wedge; }\n    axis { type empty; }\n"
    (case / "0" / "U").write_text(HEADER.format(cls="volVectorField", obj="U") + f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({c.mean_velocity:.8g} 0 0);
boundaryField
{{
    inlet {{ type fixedProfile; profile table ({_poiseuille_table(c)}); direction (0 1 0); origin 0; }}
    outlet {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}
    wall {{ type noSlip; }}
{wedge}}}
""")
    (case / "0" / "p").write_text(HEADER.format(cls="volScalarField", obj="p") + f"""
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    inlet {{ type zeroGradient; }}
    outlet {{ type fixedValue; value uniform 0; }}
    wall {{ type zeroGradient; }}
{wedge}}}
""")
    if rans:
        # laminar-like inflow: 1% intensity, mixing length 0.07 D
        k_in = 1.5 * (0.01 * c.mean_velocity) ** 2
        om_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.07 * c.diameter)
        for name, dim, val, wallbc in (
                ("k", "[0 2 -2 0 0 0 0]", k_in, "fixedValue; value uniform 1e-14"),
                ("omega", "[0 0 -1 0 0 0 0]", om_in, f"omegaWallFunction; value uniform {om_in:.8g}"),
                ("nut", "[0 2 -1 0 0 0 0]", 0.0, "nutLowReWallFunction; value uniform 0")):
            inlet = "calculated; value uniform 0" if name == "nut" else f"fixedValue; value uniform {val:.8g}"
            outlet = "calculated; value uniform 0" if name == "nut" else \
                f"inletOutlet; inletValue uniform {val:.8g}; value uniform {val:.8g}"
            (case / "0" / name).write_text(HEADER.format(cls="volScalarField", obj=name) + f"""
dimensions      {dim};
internalField   uniform {val:.8g};
boundaryField
{{
    inlet {{ type {inlet}; }}
    outlet {{ type {outlet}; }}
    wall {{ type {wallbc}; }}
{wedge}}}
""")
    (case / "case.json").write_text(json.dumps(asdict(c), indent=1))


def _read_points(path: Path):
    text = path.read_text()
    m = re.search(r"\n(\d+)\s*\n\(", text)
    n = int(m.group(1))
    end = text.index("\n)", m.end())
    arr = np.array(" ".join(re.findall(r"\(([^()]+)\)", text[m.end():end])).split(), dtype=float).reshape(-1, 3)
    assert len(arr) == n
    return text[:m.start()], arr, text[end + 2:]


def apply_stenosis(case: Path, c: StenosisCase) -> None:
    path = Path(case) / "constant" / "polyMesh" / "points"
    head, pts, tail = _read_points(path)
    scale = c.radius(pts[:, 0]) / c.r0
    pts[:, 1] *= scale
    pts[:, 2] *= scale
    body = "\n".join(f"({x:.12g} {y:.12g} {z:.12g})" for x, y, z in pts)
    path.write_text(f"{head}\n{len(pts)}\n(\n{body}\n){tail}")


# ------------------------------------------------------------------------------------------- results

def _internal_field(path: Path, ncomp: int) -> np.ndarray:
    text = path.read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", text)
    if m is None:
        u = re.search(r"internalField\s+uniform\s+\(?([^;)]+)\)?;", text)
        return np.array(u.group(1).split(), dtype=float)
    n = int(m.group(1))
    body = text[m.end():text.index("\n)", m.end())]
    vals = np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float)
    return vals.reshape(n, ncomp) if ncomp > 1 else vals


def latest_time(case: Path) -> Path:
    times = [(float(p.name), p) for p in Path(case).iterdir() if p.is_dir() and re.fullmatch(r"[0-9.eE+-]+", p.name)]
    return max(times)[1]


def axial_profile(case: Path, c: StenosisCase) -> dict:
    """Volume-weighted (= area-weighted in a wedge) mean p and axial U per axial station."""
    t = latest_time(case)
    C = _internal_field(t / "C", 3)
    V = _internal_field(t / "V", 1)
    p = _internal_field(t / "p", 1) * c.density
    U = _internal_field(t / "U", 3)
    xk = np.round(C[:, 0], 10)
    xs, inv = np.unique(xk, return_inverse=True)
    w = np.bincount(inv, V)
    pm = np.bincount(inv, V * p) / w
    um = np.bincount(inv, V * U[:, 0]) / w
    out = {"x": xs, "p": pm, "u": um, "u_max": float(U[:, 0].max()),
           "x_u_max": float(C[np.argmax(U[:, 0]), 0])}
    if (t / "yPlus").exists():
        txt = (t / "yPlus").read_text()
        m = re.search(r"wall\s*\{[^}]*?value\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(([^)]*)\)", txt, re.S)
        if m:
            out["y_plus_max"] = float(np.max(np.array(m.group(2).split(), dtype=float)))
    return out


def pressure_loss(prof: dict, c: StenosisCase, up_station_d: float = 2.0, down_station_d: float = 20.0) -> dict:
    """Stenosis pressure loss (Pa).

    dp_total: mean p at 2 D upstream of the stenosis minus mean p at 20 D downstream of it.
    dp_excess: dp_total minus the Poiseuille drop of the uniform tube over the same distance, i.e. the
    loss the stenosis adds to a 1D model that already carries the tube's viscous resistance (the label
    definition of hemocouple and of the Young-Tsai lumped model)."""
    xa = c.x_start - up_station_d * c.diameter
    xb = c.x_end + down_station_d * c.diameter
    pa = float(np.interp(xa, prof["x"], prof["p"]))
    pb = float(np.interp(xb, prof["x"], prof["p"]))
    pois = 8 * c.viscosity * c.flow * (xb - xa) / (math.pi * c.r0 ** 4)
    return {"dp_total": pa - pb, "dp_excess": pa - pb - pois, "dp_poiseuille_ref": pois, "x_a": xa, "x_b": xb}


def run_case(foam: DockerFoam, case: Path, c: StenosisCase, n_iter: int = 4000) -> dict:
    case = Path(case)
    write_case(case, c, n_iter)
    foam.run(case, "blockMesh", log="log.blockMesh")
    apply_stenosis(case, c)
    foam.run(case, "checkMesh", log="log.checkMesh", check=False)
    foam.run(case, "simpleFoam", log="log.simpleFoam")
    foam.run(case, "postProcess -latestTime -funcs '(writeCellCentres writeCellVolumes)'", log="log.post")
    prof = axial_profile(case, c)
    loss = pressure_loss(prof, c)
    log = (case / "log.simpleFoam").read_text()
    iters = [int(x) for x in re.findall(r"\nTime = (\d+)", log)]
    last = log[log.rfind("\nTime = "):]
    resid = {f: float(v) for f, v in re.findall(r"Solving for (\w+), Initial residual = ([0-9.eE+-]+)", last)}
    converged = resid.get("p", 1.0) < 1e-5 and max(resid.get(f, 0.0) for f in ("Ux", "Uy", "k", "omega")) < 1e-5
    res = {"case": asdict(c), "tag": c.tag(), "flow": c.flow, "re_throat": c.re_throat,
           "u_max": prof["u_max"], "x_u_max": prof["x_u_max"], "y_plus_max": prof.get("y_plus_max"),
           "iterations": iters[-1] if iters else None, "converged": converged,
           "residuals": {k: v for k, v in resid.items() if k != "Uz"}, **loss}
    np.savez_compressed(case / "profile.npz", x=prof["x"], p=prof["p"], u=prof["u"])
    (case / "result.json").write_text(json.dumps(res, indent=1))
    return res


# ------------------------------------------------------------------------------------------- 3D LES

@dataclass(frozen=True)
class LesSpec:
    """3D O-grid LES of one StenosisCase (pimpleFoam, WALE). The stenosis throat is shifted off-axis by
    `eccentricity` x D (Varghese et al. 2007, J Fluid Mech 582:253, used 0.05 D) so that the jet does not
    stay artificially axisymmetric. Statistics: fieldAverage of U and p over the second half of the run."""
    case: StenosisCase
    n_square: int = 16            # cells along each side of the centre block (and per quarter of the circle)
    n_radial: int = 24            # cells across the outer blocks
    wall_ratio: float = 0.15      # outer-block radial expansion, last / first
    eccentricity: float = 0.05
    flow_throughs: float = 2.0    # run length in domain flow-through times (L / U_mean)
    max_co: float = 0.7
    n_procs: int = 16


def block_mesh_3d(spec: LesSpec) -> str:
    c, f = spec.case, spec.case.refine
    D = c.diameter
    xs = [0.0, c.x_start, c.x_end, c.x_end + c.near_d * D, c.length]
    ends = [(D / 10, D / 60), (D / 60, D / 60), (D / 60, D / 20), (D / 20, D / 8)]
    nq, nr = max(4, int(round(spec.n_square * f))), max(4, int(round(spec.n_radial * f)))
    sq = 0.55 * c.r0 / math.sqrt(2)       # half-side of the centre square
    ang = [math.radians(a) for a in (45, 135, 225, 315)]
    verts = []
    for x in xs:
        verts += [(x, sq * math.copysign(1, math.cos(a)), sq * math.copysign(1, math.sin(a))) for a in ang]
        verts += [(x, c.r0 * math.cos(a), c.r0 * math.sin(a)) for a in ang]
    vtxt = "\n".join(f"    ({x:.10g} {y:.10g} {z:.10g})" for x, y, z in verts)
    blocks, edges, inlet, outlet, wall = [], [], [], [], []
    for k in range(4):
        n_ax, g_ax = _graded(xs[k + 1] - xs[k], ends[k][0] / f, ends[k][1] / f)
        b, t = 8 * k, 8 * (k + 1)
        s = [b + i for i in range(4)]
        cc = [b + 4 + i for i in range(4)]
        st = [t + i for i in range(4)]
        ct = [t + 4 + i for i in range(4)]
        blocks.append(f"    hex ({s[0]} {s[1]} {s[2]} {s[3]} {st[0]} {st[1]} {st[2]} {st[3]}) ({nq} {nq} {n_ax}) "
                      f"simpleGrading (1 1 {g_ax:.6g})")
        if k == 0:
            inlet.append(f"({s[0]} {s[1]} {s[2]} {s[3]})")
        if k == 3:
            outlet.append(f"({st[0]} {st[1]} {st[2]} {st[3]})")
        for i in range(4):
            j = (i + 1) % 4
            blocks.append(f"    hex ({s[i]} {cc[i]} {cc[j]} {s[j]} {st[i]} {ct[i]} {ct[j]} {st[j]}) ({nr} {nq} {n_ax}) "
                          f"simpleGrading ({spec.wall_ratio:.6g} 1 {g_ax:.6g})")
            wall.append(f"({cc[i]} {cc[j]} {ct[j]} {ct[i]})")
            if k == 0:
                inlet.append(f"({s[i]} {cc[i]} {cc[j]} {s[j]})")
            if k == 3:
                outlet.append(f"({st[i]} {ct[i]} {ct[j]} {st[j]})")
    for k, x in enumerate(xs):
        for i in range(4):
            a = ang[i] + math.radians(45)
            edges.append(f"    arc {8 * k + 4 + i} {8 * k + 4 + (i + 1) % 4} ({x:.10g} {c.r0 * math.cos(a):.10g} {c.r0 * math.sin(a):.10g})")

    def patch(name, kind, faces):
        return f"    {name}\n    {{\n        type {kind};\n        faces\n        (\n            " + \
            "\n            ".join(faces) + "\n        );\n    }"

    return HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
scale 1;
vertices
(
{vtxt}
);
blocks
(
{chr(10).join(blocks)}
);
edges
(
{chr(10).join(edges)}
);
boundary
(
{patch("inlet", "patch", inlet)}
{patch("outlet", "patch", outlet)}
{patch("wall", "wall", wall)}
);
"""


def apply_stenosis_3d(case: Path, spec: LesSpec) -> None:
    c = spec.case
    path = Path(case) / "constant" / "polyMesh" / "points"
    head, pts, tail = _read_points(path)
    r = c.radius(pts[:, 0])
    scale = r / c.r0
    dip = (c.r0 - r) / max(c.r0 - c.rt, 1e-30)
    pts[:, 1] = pts[:, 1] * scale + spec.eccentricity * c.diameter * dip
    pts[:, 2] *= scale
    body = "\n".join(f"({x:.12g} {y:.12g} {z:.12g})" for x, y, z in pts)
    path.write_text(f"{head}\n{len(pts)}\n(\n{body}\n){tail}")


def _boundary_field(path: Path, patch: str, ncomp: int) -> np.ndarray:
    text = path.read_text()
    i = text.index("boundaryField")
    m = re.search(patch + r"\s*\{[^}]*?value\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", text[i:], re.S)
    n = int(m.group(1))
    start = i + m.end()
    body = text[start:text.index("\n)", start)]
    return np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float).reshape(n, ncomp)


def write_les_case(case: Path, spec: LesSpec, foam: DockerFoam) -> None:
    """Mesh (blockMesh, stenosis, checkMesh), Poiseuille inlet from the inlet face centres, LES dictionaries."""
    c = spec.case
    case = Path(case)
    for d in ("0", "constant", "system"):
        (case / d).mkdir(parents=True, exist_ok=True)
    (case / "system" / "blockMeshDict").write_text(block_mesh_3d(spec))
    t_end = spec.flow_throughs * c.length / c.mean_velocity
    t_avg = 0.5 * t_end
    (case / "system" / "controlDict").write_text(HEADER.format(cls="dictionary", obj="controlDict") + f"""
application     pimpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {t_end:.6g};
deltaT          1e-6;
adjustTimeStep  yes;
maxCo           {spec.max_co};
writeControl    adjustable;
writeInterval   {t_end / 10:.6g};
purgeWrite      2;
writeFormat     ascii;
writePrecision  10;
timePrecision   10;
runTimeModifiable false;
functions
{{
    average
    {{
        type            fieldAverage;
        libs            (fieldFunctionObjects);
        timeStart       {t_avg:.6g};
        writeControl    writeTime;
        fields ( U {{ mean on; prime2Mean on; base time; }} p {{ mean on; prime2Mean off; base time; }} );
    }}
    inletFlux {{ type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name inlet;
                operation sum; fields (phi); writeFields false; writeControl timeStep; writeInterval 200; log false; }}
}}
""")
    (case / "system" / "fvSchemes").write_text(HEADER.format(cls="dictionary", obj="fvSchemes") + """
ddtSchemes      { default backward; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss LUST grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes   { default corrected; }
""")
    (case / "system" / "fvSolution").write_text(HEADER.format(cls="dictionary", obj="fvSolution") + """
solvers
{
    p { solver GAMG; smoother DICGaussSeidel; nPreSweeps 0; nPostSweeps 2; cacheAgglomeration true;
        nCellsInCoarsestLevel 100; agglomerator faceAreaPair; mergeLevels 1; tolerance 1e-6; relTol 0.05; }
    Phi { $p; tolerance 1e-8; relTol 0; }
    pFinal { $p; relTol 0.01; }        // final residual ~1e-5 of initial; continuity error ~3e-10 per step (smoke test)
    "(U|UFinal)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
potentialFlow { nNonOrthogonalCorrectors 2; }
""")
    (case / "system" / "decomposeParDict").write_text(HEADER.format(cls="dictionary", obj="decomposeParDict") + f"""
numberOfSubdomains {spec.n_procs};
method          scotch;
""")
    (case / "constant" / "transportProperties").write_text(
        HEADER.format(cls="dictionary", obj="transportProperties") + f"\ntransportModel Newtonian;\nnu {c.nu:.10g};\n")
    (case / "constant" / "turbulenceProperties").write_text(HEADER.format(cls="dictionary", obj="turbulenceProperties") + """
simulationType LES;
LES { LESModel WALE; turbulence on; printCoeffs on; delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }
""")
    # mesh first: the inlet values need the face centres
    foam.run(case, "blockMesh", log="log.blockMesh")
    apply_stenosis_3d(case, spec)
    foam.run(case, "checkMesh", log="log.checkMesh", check=False)
    for name, dim, val in (("U", "[0 1 -1 0 0 0 0]", "(0 0 0)"), ("p", "[0 2 -2 0 0 0 0]", "0"),
                           ("nut", "[0 2 -1 0 0 0 0]", "0")):
        kind = "volVectorField" if name == "U" else "volScalarField"
        bc = {"U": ("fixedValue; value uniform (0 0 0)", "inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0)", "noSlip"),
              "p": ("zeroGradient", "fixedValue; value uniform 0", "zeroGradient"),
              "nut": ("zeroGradient", "zeroGradient", "zeroGradient")}[name]
        (case / "0" / name).write_text(HEADER.format(cls=kind, obj=name) + f"""
dimensions      {dim};
internalField   uniform {val};
boundaryField
{{
    inlet {{ type {bc[0]}; }}
    outlet {{ type {bc[1]}; }}
    wall {{ type {bc[2]}; }}
}}
""")
    foam.run(case, "postProcess -time 0 -func writeCellCentres", log="log.centres")
    Cf = _boundary_field(case / "0" / "C", "inlet", 3)
    r2 = (Cf[:, 1] ** 2 + Cf[:, 2] ** 2) / c.r0 ** 2
    u = np.clip(2 * c.mean_velocity * (1 - r2), 0, None)
    vals = "\n".join(f"({ui:.10g} 0 0)" for ui in u)
    U = (case / "0" / "U").read_text().replace(
        "inlet { type fixedValue; value uniform (0 0 0); }",
        f"inlet {{ type fixedValue; value nonuniform List<vector> {len(u)}\n(\n{vals}\n); }}")
    U = U.replace("internalField   uniform (0 0 0);", f"internalField   uniform ({c.mean_velocity:.8g} 0 0);")
    (case / "0" / "U").write_text(U)
    (case / "0" / "C").unlink(missing_ok=True)
    foam.run(case, "potentialFoam", log="log.potentialFoam")   # start from potential flow, not a plug
    (case / "0" / "Phi").unlink(missing_ok=True)
    cd = case / "system" / "controlDict"     # mesh/inlet written ascii (parsed here); run output binary
    cd.write_text(cd.read_text().replace("writeFormat     ascii;", "writeFormat     binary;"))
    (case / "les.json").write_text(json.dumps({**asdict(spec), "t_end": t_end, "t_avg": t_avg}, indent=1, default=str))


def _axial_planes(case: Path) -> np.ndarray:
    """Distinct x of the mesh points (the stenosis mapping moves only y, z), i.e. the axial cell faces."""
    _, pts, _ = _read_points(Path(case) / "constant" / "polyMesh" / "points")
    return np.unique(np.round(pts[:, 0], 9))


def les_profile(case: Path, c: StenosisCase, t: Path | None = None, p_mean: np.ndarray | None = None) -> dict:
    """Section means of time-averaged p and axial U of a reconstructed, ascii LES result; cells are binned
    between axial planes (centroid x differs slightly within a section where the wall tapers).
    t: time directory (default: the latest); p_mean: kinematic mean pressure per cell to use instead of
    the stored pMean (statistical-convergence check, scripts/s4_les_conv.py)."""
    t = latest_time(case) if t is None else Path(t)
    planes = _axial_planes(case)
    C = _internal_field(t / "C", 3)
    V = _internal_field(t / "V", 1)
    p = (_internal_field(t / "pMean", 1) if p_mean is None else p_mean) * c.density
    U = _internal_field(t / "UMean", 3)
    R = _internal_field(t / "UPrime2Mean", 6)          # xx xy xz yy yz zz
    k = 0.5 * (R[:, 0] + R[:, 3] + R[:, 5])
    idx = np.clip(np.searchsorted(planes, C[:, 0]) - 1, 0, len(planes) - 2)
    n = len(planes) - 1
    w = np.bincount(idx, V, n)
    ok = w > 0
    xs = 0.5 * (planes[1:] + planes[:-1])
    pm = np.bincount(idx, V * p, n)[ok] / w[ok]
    um = np.bincount(idx, V * U[:, 0], n)[ok] / w[ok]
    km = np.bincount(idx, V * k, n)[ok] / w[ok]
    return {"x": xs[ok], "p": pm, "u": um, "k": km, "u_max": float(U[:, 0].max()),
            "x_u_max": float(C[np.argmax(U[:, 0]), 0]), "k_max": float(k.max()),
            "x_k_max": float(C[np.argmax(k), 0]), "time": float(t.name)}


def run_les(foam: DockerFoam, case: Path, spec: LesSpec, end_time: float | None = None) -> dict:
    """decomposePar, pimpleFoam in parallel (restartable: startFrom latestTime), reconstruct the last time,
    convert to ascii, write C/V, and evaluate the time-averaged pressure loss."""
    import time
    case = Path(case)
    c = spec.case
    if not (case / "system" / "controlDict").exists():
        write_les_case(case, spec, foam)
    cd = case / "system" / "controlDict"
    if end_time is not None:      # smoke tests
        txt = re.sub(r"endTime\s+[^;]+;", f"endTime         {end_time:.6g};", cd.read_text(), count=1)
        txt = re.sub(r"writeInterval\s+[^;]+;", f"writeInterval   {end_time:.6g};", txt, count=1)
        cd.write_text(re.sub(r"timeStart\s+[^;]+;", "timeStart       0;", txt))
    t0 = time.time()
    dp = case / "system" / "decomposeParDict"
    dp.write_text(re.sub(r"numberOfSubdomains\s+\d+;", f"numberOfSubdomains {spec.n_procs};", dp.read_text()))
    if not (case / f"processor{spec.n_procs - 1}").exists() or (case / f"processor{spec.n_procs}").exists():
        foam.run(case, "decomposePar -force", log="log.decomposePar")
    foam.run(case, f"mpirun --allow-run-as-root -np {spec.n_procs} pimpleFoam -parallel",
             log=f"log.pimpleFoam.{int(t0)}")
    foam.run(case, "reconstructPar -latestTime", log="log.reconstructPar")
    cd.write_text(cd.read_text().replace("writeFormat     binary;", "writeFormat     ascii;"))
    foam.run(case, "foamFormatConvert -latestTime", log="log.convert")
    foam.run(case, "postProcess -latestTime -funcs '(writeCellCentres writeCellVolumes)'", log="log.post")
    cd.write_text(cd.read_text().replace("writeFormat     ascii;", "writeFormat     binary;"))
    prof = les_profile(case, c)
    res = {**asdict(c), **pressure_loss(prof, c), "u_max": prof["u_max"], "x_u_max": prof["x_u_max"],
           "k_max": prof["k_max"], "x_k_max": prof["x_k_max"], "time": prof["time"],
           "wall_s": time.time() - t0, "method": "LES-WALE", "eccentricity": spec.eccentricity}
    np.savez(case / "profile.npz", **{k: v for k, v in prof.items() if isinstance(v, np.ndarray)})
    (case / "result.json").write_text(json.dumps(res, indent=1))
    return res
