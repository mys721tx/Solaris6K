from constants import CELESTIAL_BODIES
from jobs import run_body_jobs
from trajectories import load_trajectory


def declination_range(dec_deg):
    """Return the minimum, maximum, and span."""
    dec_min = float(dec_deg.min())
    dec_max = float(dec_deg.max())
    return dec_min, dec_max, dec_max - dec_min


def process_body(body):
    trajectory = load_trajectory(body, ["dec_detrended"])
    return body, *declination_range(trajectory["dec_detrended"])


def main():
    jobs = [(body.name,) for body in CELESTIAL_BODIES]
    for body, dec_min, dec_max, span in sorted(run_body_jobs(process_body, jobs)):
        print(
            f"{body.upper()} declination range: "
            f"min={dec_min:.6f} deg, "
            f"max={dec_max:.6f} deg, "
            f"span={span:.6f} deg"
        )


if __name__ == "__main__":
    main()
