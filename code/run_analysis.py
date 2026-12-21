"""Reproduce the analysis from the four sibling data files. Run with python run_analysis.py."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.metadata
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
from datetime import datetime
from inputs import prepare

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=HERE.parent/"data")
    parser.add_argument("--output-dir", type=Path, default=HERE.parent/"results")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                        help="Number of simultaneous independent oxygen runs (1 to 4)")
    args = parser.parse_args()
    if not 1 <= args.workers <= 4:
        parser.error("--workers must be between 1 and 4")
    rscript = os.environ.get("RSCRIPT") or shutil.which("Rscript")
    if not rscript:
        parser.error("Install R and put Rscript on PATH or set RSCRIPT to its executable.")
    data, output = args.data_dir.resolve(), args.output_dir.resolve()
    if output == data or data in output.parents:
        parser.error("Choose an output directory outside the data directory.")
    output.mkdir(parents=True,exist_ok=True)
    tag = datetime.now().strftime("run_%Y%m%d_%H%M%S")
    staging = Path(tempfile.mkdtemp(prefix=".running_",dir=output))
    print(f"Data: {data}\nWorking directory: {staging}",flush=True)
    def run_r(name, *arguments, log_name):
        with (staging/(log_name+".log")).open("w",encoding="utf-8") as log:
            proc = subprocess.run([rscript,str(HERE/name),*map(str,arguments)],stdout=log,stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(f"{name} failed. See {staging/(log_name+'.log')}")
    def oxygen(basis):
        run_r("oxygen_models.R",staging/"endpoint.csv",basis,staging/"oxygen"/basis,log_name="oxygen_"+basis)
    e,b = prepare(data,staging)
    print("Input formulas and oxygen traces verified. Fitting R models.",flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        tasks = [pool.submit(oxygen,basis) for basis in
                 ("wet_mass","saturation50","per_survivor","estimated_dry_mass")]
        from environment import environment
        environment(data,staging)
        run_r("endpoint_models.R",HERE,staging,log_name="endpoint_models")
        for task in tasks:
            task.result()
    run_r("figures.R",staging,log_name="figures")
    from results import publish
    publish(staging)
    versions = "\n".join(f"{k} {importlib.metadata.version(k)}" for k in
                          ("pandas","numpy","scipy","openpyxl","matplotlib"))
    (staging/"python_session.txt").write_text(f"Python {platform.python_version()}\n{versions}\n",encoding="utf-8")
    # Each completed run gets its own name. Previously published runs are never replaced.
    destination=output/(tag+"_"+staging.name.split("_")[-1])
    staging.rename(destination)
    print(f"Completed: {destination}",flush=True)


if __name__ == "__main__":
    main()
