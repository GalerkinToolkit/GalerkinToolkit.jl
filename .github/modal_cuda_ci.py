"""Modal L4 GPU runner for GalerkinToolkit.jl CUDA correctness tests.

Usage (local or CI):
    modal run .github/modal_cuda_ci.py

Optional environment variables:
    JULIA_VERSION         Julia Docker tag prefix (default: "1.13")
    CUDA_RUNTIME_VERSION  CUDA runtime JLL version to pin (default: "12.6")
"""

import os
import shutil
import subprocess
from pathlib import Path

import modal

JULIA_VERSION = os.environ.get("JULIA_VERSION", "1.13")
CUDA_RUNTIME_VERSION = os.environ.get("CUDA_RUNTIME_VERSION", "12.6")
REPO_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE_DIR = Path("/opt/gt_workspace")
READONLY_REPO_DIR = Path("/src_readonly/GalerkinToolkit.jl")

app = modal.App("galerkintoolkit-cuda-ci")
nv_cache = modal.Volume.from_name("gt-cuda-nv-cache", create_if_missing=True)

image = (
    modal.Image.from_registry(f"julia:{JULIA_VERSION}-bookworm", add_python="3.12")
    .env(
        {
            "JULIA_DEPOT_PATH": "/opt/julia_depot:",
            # Portable x86_64 target so CPU-built pkgimages stay valid on L4 nodes.
            "JULIA_CPU_TARGET": "generic;sandybridge,-xsaveopt,clone_all;haswell,-rdrnd,base(1)",
            "JULIA_PKG_PRECOMPILE_AUTO": "0",
            "CUDA_CACHE_PATH": "/cache/nv",
            "CUDA_CACHE_MAXSIZE": "2147483648",
        }
    )
    # Copy only Project.toml files into the image build layer so normal edits to
    # src/, ext/, or test/cuda/*.jl reuse this cached dependency layer.
    .add_local_file(
        str(REPO_ROOT / "Project.toml"),
        f"{WORKSPACE_DIR}/Project.toml",
        copy=True,
    )
    .add_local_file(
        str(REPO_ROOT / "test/cuda/Project.toml"),
        f"{WORKSPACE_DIR}/test/cuda/Project.toml",
        copy=True,
    )
    # Resolve dependencies, pin CUDA runtime artifacts, and precompile all
    # third-party packages on CPU during image build.
    # Keep each command single-line because Modal emits one Dockerfile RUN line per entry.
    .run_commands(
        f"mkdir -p {WORKSPACE_DIR}/src {WORKSPACE_DIR}/ext /opt/cuda_env",
        f"echo 'module GalerkinToolkit end' > {WORKSPACE_DIR}/src/GalerkinToolkit.jl",
        f"echo 'module GalerkinToolkitCUDAExt end' > {WORKSPACE_DIR}/ext/GalerkinToolkitCUDAExt.jl",
        (
            f"julia --project={WORKSPACE_DIR}/test/cuda -e '"
            f'using Pkg; Pkg.develop(path="{WORKSPACE_DIR}"); '
            "Pkg.instantiate(; allow_autoprecomp=false); "
            f'using CUDA; CUDA.set_runtime_version!(v"{CUDA_RUNTIME_VERSION}")'
            "'"
        ),
        (
            f"julia --project={WORKSPACE_DIR}/test/cuda -e '"
            "using Pkg; Pkg.precompile(); using CUDA; "
            "try; CUDA.precompile_runtime(); catch err; "
            '@warn "Skipping CUDA.precompile_runtime() during CPU image build" exception=err; end'
            "'"
        ),
        f"cp {WORKSPACE_DIR}/test/cuda/Manifest.toml /opt/cuda_env/Manifest.toml",
        f"cp {WORKSPACE_DIR}/test/cuda/LocalPreferences.toml /opt/cuda_env/LocalPreferences.toml",
        f"rm -rf {WORKSPACE_DIR}",
    )
    # Mount the repository at container startup (copy=False avoids image rebuilds).
    .add_local_dir(
        str(REPO_ROOT),
        remote_path=str(READONLY_REPO_DIR),
        copy=False,
        ignore=[
            ".git",
            ".claude",
            ".vscode",
            "docs/build",
            "local_reference",
            "output",
            "pictures",
            "GalerkinToolkitExamples_output",
            "test/cuda/Manifest.toml",
            "test/cuda/LocalPreferences.toml",
            "*.vtu",
            "*.pvd",
            "*.pvtu",
            "*.cov",
            "*.mem",
            "*.tar*",
            "*.zst",
            "__pycache__",
        ],
    )
)


@app.function(
    image=image,
    gpu="L4",
    cpu=4.0,          # 4 physical cores (8 vCPUs) for fast incremental Julia compilation
    memory=16384,     # 16 GiB RAM
    timeout=3600,     # Hard 60-minute server-side timeout
    volumes={"/cache/nv": nv_cache},
)
def run_cuda_tests():
    if WORKSPACE_DIR.exists():
        shutil.rmtree(WORKSPACE_DIR)
    shutil.copytree(READONLY_REPO_DIR, WORKSPACE_DIR)

    # Restore the image-built Manifest.toml and CUDA LocalPreferences.toml so
    # precompiled third-party dependencies hit the depot cache offline.
    shutil.copy("/opt/cuda_env/Manifest.toml", WORKSPACE_DIR / "test/cuda/Manifest.toml")
    shutil.copy(
        "/opt/cuda_env/LocalPreferences.toml",
        WORKSPACE_DIR / "test/cuda/LocalPreferences.toml",
    )

    try:
        subprocess.run(["nvidia-smi"], check=True)
        subprocess.run(
            [
                "julia",
                "--project=test/cuda",
                "-e",
                (
                    "using Pkg; "
                    "Pkg.offline(true); "
                    "Pkg.precompile(); "
                    "Pkg.offline(false); "
                    "using CUDA; "
                    "CUDA.versioninfo()"
                ),
            ],
            cwd=WORKSPACE_DIR,
            check=True,
        )
        subprocess.run(
            ["julia", "--project=test/cuda", "test/cuda/runtests.jl"],
            cwd=WORKSPACE_DIR,
            check=True,
        )
    finally:
        nv_cache.commit()


@app.local_entrypoint()
def main():
    run_cuda_tests.remote()
