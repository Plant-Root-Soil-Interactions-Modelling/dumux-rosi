"""Continue a water simulation by appending directly to its source results."""

import argparse
import os

from mainExudate_water import XcGrowth


def main():
    parser = argparse.ArgumentParser(
        description="Continue a water simulation and append output in-place",
        epilog="This modifies the restart directory directly; no output copy is made.",
    )
    parser.add_argument("soil_type", choices=("loam", "sand"))
    parser.add_argument(
        "--restart-dir",
        help="Source results directory; defaults to the matching flowonly run",
    )
    parser.add_argument(
        "--start-time",
        type=float,
        help="Saved restart time in days; defaults to the latest checkpoint",
    )
    parser.add_argument(
        "--end-time",
        type=float,
        default=60.0,
        help="Absolute simulation end time in days (default: 60)",
    )
    args = parser.parse_args()

    restart_dir = args.restart_dir
    if restart_dir is None:
        restart_dir = os.path.join(
            "./results_flowonly", f"{args.soil_type}")

    XcGrowth(
        {"soil_type": args.soil_type},
        restart_dir=restart_dir,
        end_time=args.end_time,
        start_time=args.start_time,
    )


if __name__ == "__main__":
    main()


# mpiexec -n 1 python3 mainExudate_water_continue.py loam --restart-dir ./results_flowonly/loam_cluster_run
