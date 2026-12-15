# Written by Tianchu Zeng and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""
CBIG cluster entry point for the Zeng2026_DELSSOME unit test.

The CBIG unit-test runner ($CBIG_CODE_DIR/unit_tests/CBIG_Python_Projects_UnitTests.sh) runs
``python -m unittest discover`` on this folder from the compiler node. The examples in
test_CBIG_DELSSOME_unit_test.py keep a CPU busy for about 15 minutes, so they should run on a
compute node instead. When this module is discovered outside a PBS job it

  1. marks the tests in test_CBIG_DELSSOME_unit_test.py as skipped in this process, and
  2. submits CBIG_DELSSOME_unit_test.sh as one PBS job, waits for the job to end, and passes
     only if the job's unittest summary is a plain "OK" (no failures, no skipped tests).

Inside the job the wrapper runs test_CBIG_DELSSOME_unit_test.py directly, so this module is not
imported there and the examples run for real. If discovery itself runs inside a PBS job
($PBS_JOBID is set), nothing is skipped or submitted and the examples run in that job.

Job logs go to output/job_logs/ next to this file. They are deleted when the test passes and
kept when it fails.
"""

import os
import re
import shlex
import shutil
import socket
import subprocess
import time
import unittest

import test_CBIG_DELSSOME_unit_test as examples_suite

HERE = os.path.dirname(os.path.abspath(__file__))
WRAPPER = os.path.join(HERE, "CBIG_DELSSOME_unit_test.sh")
LOG_DIR = os.path.join(HERE, "output", "job_logs")
JOB_NAME = "DELSSOME_unittest"
# One CPU, as in the runs the reference outputs were checked against. The whole suite took
# 12-15 min and under 4 GB there.
WALLTIME = "02:00:00"
MEM = "16G"
POLL_SECONDS = 60
# Queue time included. Past this the job is deleted and the test fails.
MAX_WAIT_SECONDS = 12 * 3600
IN_JOB = "PBS_JOBID" in os.environ

if not IN_JOB:
    unittest.skip("run in a PBS job by test_CBIG_DELSSOME_unit_test_job.py")(examples_suite.TestDELSSOMEExamples)


def run_on_headnode(cmd):
    """Run a shell command on the headnode; ssh there first unless this is the headnode."""
    if socket.gethostname().split(".")[0] != "headnode":
        cmd = "ssh headnode " + shlex.quote(cmd)
    return subprocess.run(cmd, shell=True, capture_output=True, text=True)


def submit_job(out_log, err_log):
    """Submit CBIG_DELSSOME_unit_test.sh with CBIG_pbsubmit and return the PBS job ID."""
    job_cmd = ["/bin/bash", WRAPPER]
    testdata = os.environ.get("CBIG_TESTDATA_DIR")
    if testdata:
        # qsub -V passes on the headnode login environment, not this one.
        job_cmd = ["/usr/bin/env", f"CBIG_TESTDATA_DIR={testdata}"] + job_cmd
    # Off the headnode, CBIG_pbsubmit sends the command over ssh, so it must stay one command
    # with arguments: a ";" would be run by the headnode shell instead of the job.
    pbsubmit = os.path.join(os.environ["CBIG_CODE_DIR"], "setup", "CBIG_pbsubmit")
    args = [pbsubmit, "-cmd", shlex.join(job_cmd), "-walltime", WALLTIME, "-mem", MEM,
            "-name", JOB_NAME, "-joberr", err_log, "-jobout", out_log]
    result = subprocess.run(args, capture_output=True, text=True)
    print(result.stdout)
    # qsub prints the job ID, e.g. "3550352.headnode", on a line of its own.
    job_ids = re.findall(r"^\s*(\d+\.\S+)\s*$", result.stdout, flags=re.MULTILINE)
    if result.returncode != 0 or not job_ids:
        raise RuntimeError(f"Job submission failed (exit {result.returncode}).\n"
                           f"--- stdout ---\n{result.stdout}\n--- stderr ---\n{result.stderr}")
    return job_ids[-1]


def wait_for_job(job_id):
    """Wait until the job leaves the queue. Return False if it is still there at the time limit."""
    start = time.time()
    ssh_failures = 0
    while time.time() - start < MAX_WAIT_SECONDS:
        result = run_on_headnode(f"qstat {job_id}")
        if result.returncode == 0:
            ssh_failures = 0
        elif result.returncode == 255 and ssh_failures < 5:
            # ssh itself failed, so qstat never ran. Try again before concluding anything.
            ssh_failures += 1
        else:
            # qstat no longer lists the job ("Unknown Job Id" or "Job has finished").
            return True
        time.sleep(POLL_SECONDS)
    return False


def wait_for_file(path, timeout=600):
    """PBS copies the job's stdout/stderr into place after the job ends; wait for that."""
    start = time.time()
    while not os.path.exists(path) and time.time() - start < timeout:
        time.sleep(10)
    return os.path.exists(path)


class TestDELSSOMEExamplesInJob(unittest.TestCase):

    @unittest.skipIf(IN_JOB, "already inside a PBS job; the examples run in this process")
    def test_examples_in_pbs_job(self):
        self.assertIn("CBIG_CODE_DIR", os.environ, "$CBIG_CODE_DIR is needed to find CBIG_pbsubmit.")
        shutil.rmtree(LOG_DIR, ignore_errors=True)
        os.makedirs(LOG_DIR)
        out_log = os.path.join(LOG_DIR, "unittest_out.log")
        err_log = os.path.join(LOG_DIR, "unittest_err.log")

        job_id = submit_job(out_log, err_log)
        print(f"Submitted {job_id}; waiting for it to finish (logs: {LOG_DIR}).")
        if not wait_for_job(job_id):
            run_on_headnode(f"qdel {job_id}")
            self.fail(f"Job {job_id} did not finish within {MAX_WAIT_SECONDS // 3600} h; deleted it.")
        self.assertTrue(wait_for_file(err_log), f"Job {job_id} ended but wrote no log at {err_log}.")

        # unittest writes its report to stderr and ends it with "OK", "OK (skipped=N)" or
        # "FAILED (...)". No such line means the job was killed (walltime or memory).
        with open(err_log) as f:
            report = f.read()
        summaries = re.findall(r"^(?:OK|FAILED)\b.*$", report, flags=re.MULTILINE)
        summary = summaries[-1].strip() if summaries else "no unittest summary"
        tail = "\n".join(report.splitlines()[-200:])
        # "OK (skipped=N)" fails too: a skip means the data under $CBIG_TESTDATA_DIR was not
        # found, and on the CBIG cluster it is supposed to be there.
        self.assertEqual(
            summary, "OK", f"Job {job_id}: {summary}. Logs kept in {LOG_DIR}.\n"
            f"--- last lines of {err_log} ---\n{tail}")
        shutil.rmtree(LOG_DIR, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
