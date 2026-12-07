"""
    job managment for the alternative (one-at-a-time swap) field scenarios

    Each scenario is the standard setup (diffusion high, sorption medium) of one soil
    in which ONE factor is taken from the other soil:
        sorption  : clay/silt-dependent sorption capacity
        roots     : root architecture
        exudation : exudation rates
        soilprops : van Genuchten parameters + initial water potential
    -> 4 swaps x 2 soils = 8 scenarios

    just check make_list(), then run file __main__
    (python3 jobs_field_alternative.py --dry-run  only prints the sbatch commands)

    use start_jobs() for multiple slurm jobs (for cluster calling sbatch)
"""
import sys; sys.path.append("../../../../../CPlantBox");  sys.path.append("../../../../../CPlantBox/src")
sys.path.append("../../../modules"); sys.path.append("../../../../build-cmake/cpp/python_binding/");
import os
import subprocess


def start_jobs(jobs, dry_run=False):
    """Submit each scenario as a separate eight-rank Slurm job."""
    jobs = list(jobs)
    if not jobs:
        return

    mpi_tasks_per_job = 32
    job_file = os.path.join("jobs", "jobs_field_alternative.sh")

    with open(job_file, "w") as fh:
        fh.write("#!/bin/bash\n")
        fh.write("#SBATCH --job-name=field_alt2\n")
        fh.write(f"#SBATCH --ntasks={mpi_tasks_per_job}\n")
        fh.write("#SBATCH --nodes=1\n")
        fh.write("#SBATCH --time=100:00:00\n")
        fh.write("#SBATCH --mem=40G\n")
        fh.write("#SBATCH --partition=cpu256\n")
        fh.write("#SBATCH --mail-type=BEGIN,END\n")
        fh.write("#SBATCH --mail-user=m.landl@fz-juelich.de\n")
        fh.write("#SBATCH --exclude=node02,node03\n")
        fh.write("#SBATCH --output=jobs/slurm-%j.out\n")
        fh.write("\n")
        fh.write("set -euo pipefail\n")
        fh.write('soil_type="$1"\n')
        fh.write('diffusion="$2"\n')
        fh.write('sorption="$3"\n')
        fh.write('decay="$4"\n')
        fh.write('output_suffix="$5"\n')
        fh.write('swap_flag="$6"   # e.g. --roots-from\n')
        fh.write('swap_soil="$7"   # loam or sand\n')
        fh.write("\n")
        fh.write("source /etc/profile.d/modules.sh\n")
        fh.write("module load openmpi/4.1.4\n")
        fh.write("cd \"$HOME/Dumux_ExudatePaper\"\n")
        fh.write("source cpbenv_exudPaper/bin/activate\n")
        fh.write("cd \"$HOME/Dumux_ExudatePaper/dumux/dumux-rosi/experimental/fixedPointIter2/scripts\"\n")
        fh.write("set +e\n")
        fh.write(
            f"mpiexec -n {mpi_tasks_per_job} python3 mainExudate_field_4iter.py "
            '"$soil_type" "$diffusion" "$sorption" "$decay" "$output_suffix" '
            '"$swap_flag" "$swap_soil"\n'
        )
        fh.write("simulation_status=$?\n")
        fh.write("set -e\n")
        fh.write('echo "Slurm live memory snapshot:"\n')
        fh.write(
            'sstat -j "$SLURM_JOB_ID" --allsteps --units=G '
            '--format=JobID,MaxRSS,AveRSS,MaxVMSize || true\n'
        )
        fh.write(
            'echo "Final accounting after completion: sacct -j '
            '$SLURM_JOB_ID --units=G '
            '--format=JobID,State,ReqMem,MaxRSS,MaxRSSNode,MaxRSSTask,AllocTRES"\n'
        )
        fh.write('exit "$simulation_status"\n')

    for job in jobs:
        cmd = ["sbatch", job_file, *map(str, job)]
        if dry_run:
            print(" ".join(cmd))
        else:
            subprocess.run(cmd, check=True)

def make_list():
    jobs = []

    # standard setup around which one factor at a time is swapped
    diffusion = 'high'
    sorption = 'medium'
    decay = 'on'
    other_soil = {'loam': 'sand', 'sand': 'loam'}
    # (name used in the output folder, command line flag of mainExudate_field_4iter.py)
    swaps = [('sorp', '--sorption-from'),
             ('roots', '--roots-from'),
             ('exu', '--exudation-from'),
             ('soil', '--soilprops-from')]

    print("Creating", len(other_soil) * len(swaps), "simulations")
    print()

    if not os.path.exists('jobs'):
        os.makedirs('jobs')

    for s, o in other_soil.items():
        for name, flag in swaps:
            # output folder: <soil>_diffusionhigh_sorptionmedium_cluster1_<name>From<Other>
            suffix = f"cluster_{name}From{o.capitalize()}"
            jobs.append([s, diffusion, sorption, decay, suffix, flag, o])

    return jobs


if __name__ == "__main__":

    # good luck
    jobs = make_list()
    start_jobs(jobs, dry_run="--dry-run" in sys.argv)
