import traceback
from concurrent.futures import ProcessPoolExecutor

from constants import WORKER_COUNT


def run_body_jobs(process_body, jobs):
    """Run process_body(*job) for each job in a pool of worker processes.

    The first item of a job is the body name. Results are returned in job
    order. Every failure is printed with its traceback. A RuntimeError is then
    raised. A killed worker counts as a failure.
    """
    results = []
    errors = []
    with ProcessPoolExecutor(max_workers=min(WORKER_COUNT, len(jobs))) as executor:
        futures = [(job[0], executor.submit(process_body, *job)) for job in jobs]
        for body, future in futures:
            try:
                results.append(future.result())
            except Exception as exc:
                errors.append((body, exc))

    if errors:
        for body, exc in errors:
            print(f"Failed {body.upper()}:")
            print("".join(traceback.format_exception(exc)))
        raise RuntimeError("One or more body jobs failed.")

    return results
