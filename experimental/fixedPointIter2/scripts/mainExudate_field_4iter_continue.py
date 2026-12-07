"""Continue a coupled simulation by appending directly to its source results."""

import argparse
import os

from mainExudate_field_4iter import XcGrowth


def main():
    parser = argparse.ArgumentParser(
        description="Continue a simulation and append output in-place to its results",
        epilog="This modifies the restart directory directly; no output copy is made.",
    )
    parser.add_argument("soil_type", choices=("loam", "sand"))
    parser.add_argument("diffusion", choices=("low","high"))
    parser.add_argument("sorption", choices=("low", "medium", "high"))
    parser.add_argument("decay", choices=("on", "off"))
    parser.add_argument(
        "--restart-dir",
        help="Source results directory; defaults to the matching test_mpi run",
    )
    parser.add_argument(
        "--end-time",
        type=float,
        default=45.0,
        help="Absolute simulation end time in days (default: 45)",
    )
    parser.add_argument(
        "--start-time",
        type=float,
        help="Saved restart time in days; defaults to the latest checkpoint",
    )
    args = parser.parse_args()

    scenario = {
        "soil_type": args.soil_type,
        "diffusion": args.diffusion,
        "sorption": args.sorption,
        "decay": args.decay,
    }
    restart_dir = args.restart_dir
    if restart_dir is None:
        run_name = (
            f"{args.soil_type}_diffusion{args.diffusion}"
            f"_sorption{args.sorption}"
            f"_decay{args.decay}"
        )
        restart_dir = os.path.join("./results_field", run_name)

    XcGrowth(
        scenario,
        restart_dir=restart_dir,
        end_time=args.end_time,
        start_time=args.start_time,
    )


if __name__ == "__main__":
    main()


# mpiexec -n 1 python3 mainExudate_field_4iter_continue.py loam high medium on --restart-dir ./results_field/loam_diffusionhigh_sorptionmedium_finalcluster
