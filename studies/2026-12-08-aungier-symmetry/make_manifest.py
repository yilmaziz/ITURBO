"""Writes MANIFEST.json for this study folder: the code version the drivers linked against, the tools, the commands,
and the sha256 of every file in the folder (run it after any rerun; `--check` compares the folder with the manifest).

    python make_manifest.py            write MANIFEST.json
    python make_manifest.py --check    list the files whose sha256 differs from MANIFEST.json (exit 1 if any)
"""
import datetime
import hashlib
import json
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
LIBS = ["turbolenza_core.lib", "turbolenza_bladegen.lib", "bladegen_core.lib", "enigma_port.lib"]
BUILD = REPO / "build" / "windows-msvc-release" / "lib"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, text=True, check=True).stdout.strip()


def files():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and p.name != "MANIFEST.json" and p.suffix not in (".exe", ".obj"))


if "--check" in sys.argv:
    m = json.loads((HERE / "MANIFEST.json").read_text(encoding="utf-8"))
    bad = [k for k, v in m["files"].items() if not (HERE / k).exists() or sha(HERE / k) != v]
    bad += [str(p.relative_to(HERE)).replace("\\", "/") for p in files() if str(p.relative_to(HERE)).replace("\\", "/") not in m["files"]]
    print("\n".join(bad) if bad else "all files match MANIFEST.json")
    sys.exit(1 if bad else 0)

manifest = {
    "study": "2026-12-08-aungier-symmetry",
    "question": "Why does the Aungier grid family give beta_out != 0 on a symmetric section at zero incidence?",
    "written": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
    "code": {
        "repository": "BladeGen (ITURBO)",
        "head": git("rev-parse", "HEAD"),
        "head_describe": git("log", "-1", "--format=%h %cI %s"),
        "working_tree_status": git("status", "--porcelain").splitlines(),
        "libraries": {n: {"sha256": sha(BUILD / n),
                          "modified": datetime.datetime.fromtimestamp((BUILD / n).stat().st_mtime).astimezone().isoformat(timespec="seconds")}
                      for n in LIBS},
        "note": ("The drivers link the release libraries of build/windows-msvc-release. They were built 2026-12-03 ~10:57, "
                 "before HEAD e06d17e (19:05); src/, apps/, cmake/ and CMakeLists.txt are identical between 6e80c5b (the v1.0.6 merge, "
                 "the last commit before the build) and e06d17e, so the libraries are of the v1.0.6 sources. Whether the work tree "
                 "was clean at build time was not recorded. The working-tree changes listed above touch tests only."),
        "repository_files_changed_by_this_study": "none (this folder is untracked, not committed)",
    },
    "tools": {"compiler": "MSVC 19.51.36260 x64 (VS 18 BuildTools), flags of compile_commands.json, see build.cmd",
              "python": "3.15.0 matplotlib 3.11.2; reportlab 5.1.3 (steps 1, 3), 5.1.0 (day 2, C:/Python315)",
              "runtime": "conda env bladegen (MKL, TBB, OCCT DLLs on PATH, see run.cmd)"},
    "case": {"section": "NACA 65-(0A10)10 kovach_sandercock (designer NACA 65, cl0 0, t/c 0.10)",
             "stagger_deg": 0, "solidity": 1, "chord_m": 0.5, "inlet_angle_deg": 0, "inlet_mach": 0.3,
             "grid_family": "aungier", "levels": ["very_coarse", "coarse", "medium", "fine", "very_fine"], "edge_nodes": "inside"},
    "case_day2_cambered": {"section": "NACA 65-(12A10)10 kovach_sandercock (designer NACA 65, cl0 1.2, t/c 0.10)",
                           "stagger_deg": 33, "solidity": 1, "chord_m": 0.5, "inlet_angle_deg": 45, "inlet_mach": 0.5,
                           "grid_family": "aungier", "levels": "very_coarse .. very_fine", "edge_nodes": "inside"},
    "steps": {
        "step1_same_nodes": {"command": "build.cmd && run.cmd out && python figures.py out && python report.py out <pdf>",
                             "report": "reports/TURBOlenza_day1_step1_same_nodes.pdf",
                             "result": "grid mirror-symmetric to 1.7e-15; general operator on the same nodes beta_out <= 9e-12 deg; "
                                       "Aungier operator 0.88..2.11 deg, TE wall-speed imbalance 13-36 % at fixed angle 0"},
        "step3_matrix_mirror": {"command": "build.cmd && run.cmd out && python figures.py out && python report.py out <pdf>",
                                "report": "reports/TURBOlenza_day1_step3_matrix_rows.pdf",
                                "result": "only rows (f-1, J) and (l+1, J) break the mirror on all levels; cause D = dA/deta - dB/dm "
                                          "with dB/dm crossing the transition: two images, +-D; mean of images -> symmetric to 1e-12"},
        "day2_one_sided": {"command": "build.cmd && run.cmd out && build_dump.cmd && run_dump.cmd out very_coarse && "
                                      "python figures_day2.py out && python figures_general.py out && "
                                      "python report_day2.py out <pdf> && python report_general.py out <pdf>",
                           "how": "Coefficients_patched.cpp (a copy of src/turbolenza/Coefficients.cpp with dm_variant, variants 0..4 "
                                  "via g_dvariant) compiled into the driver; its symbols replace the library's Coefficients.obj at "
                                  "link time (static libraries). v0 reproduces step 1 (1.507916 deg). Repository unchanged.",
                           "reports": ["reports/TURBOlenza_day2_one_sided_transitions.pdf",
                                       "reports/TURBOlenza_general_curvilinear_solver.pdf"],
                           "result": "v2 (one-sided dB/dm, dC/dm into the periodic run at the periodic transition points only): "
                                     "symmetric beta_out < 1e-9 deg on all levels (Kutta 32 passes); cambered closest to the general "
                                     "operator on every level (-0.35..-0.59 deg; today -0.42..-1.30; mean of images -1.79..-2.74); "
                                     "one-sided along whole stations (v3) or everywhere (v4) wrong (+2..+5 deg, sonic)"},
    },
    "files": {str(p.relative_to(HERE)).replace("\\", "/"): sha(p) for p in files()},
}
(HERE / "MANIFEST.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
print(f"MANIFEST.json: {len(manifest['files'])} files")
