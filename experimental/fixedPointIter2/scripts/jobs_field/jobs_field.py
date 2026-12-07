"""
    job managment
    
    just put your plan into make_list()
    then run file __main__
    
    use start_jobs() for multiple slurm jobs (for cluster calling sbatch)                     
"""
import sys; sys.path.append("../../../../../CPlantBox");  sys.path.append("../../../../../CPlantBox/src")
sys.path.append("../../../modules"); sys.path.append("../../../../build-cmake/cpp/python_binding/");
import os
import subprocess


def start_jobs(jobs):
    """Submit each scenario as a separate eight-rank Slurm job."""
    jobs = list(jobs)
    if not jobs:
        return

    mpi_tasks_per_job = 32
    job_file = os.path.join("jobs", "jobs_field.sh")

    with open(job_file, "w") as fh:
        fh.write("#!/bin/bash\n")
        fh.write("#SBATCH --job-name=field\n")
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
        fh.write("\n")
        fh.write("source /etc/profile.d/modules.sh\n")
        fh.write("module load openmpi/4.1.4\n")
        fh.write("cd \"$HOME/Dumux_ExudatePaper\"\n")
        fh.write("source cpbenv_exudPaper/bin/activate\n")
        fh.write("cd \"$HOME/Dumux_ExudatePaper/dumux/dumux-rosi/experimental/fixedPointIter2/scripts\"\n")
        fh.write("set +e\n")
        fh.write(
            f"mpiexec -n {mpi_tasks_per_job} python3 mainExudate_field_4iter.py "
            '"$soil_type" "$diffusion" "$sorption" "$decay" cluster\n'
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
        subprocess.run(["sbatch", job_file, *map(str, job)], check=True)

def make_list():
    jobs = []

    # scenario static
    soil_type = ["loam", "sand"] 
    diffusion = ['low', 'high']
    sorption = ['low', 'medium', 'high']
    decay = ['on', 'off']

    print("Creating", len(soil_type) * len(diffusion) *len(sorption), "simulations")
    print()
    
    if not os.path.exists('jobs'):
        os.makedirs('jobs')

    for s in soil_type:
        for d in diffusion:
            for p in sorption:
                for c in decay:
                    if (d == 'high' and p == 'medium') or (d == 'high' and c == 'on') or (p == 'medium' and c == 'on'):
                        jobs.append([s, d, p, c])

    return jobs


if __name__ == "__main__":

    # good luck
    jobs = make_list()
    start_jobs(jobs)  