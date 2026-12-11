"""Run the lock-recovery CLI against isolated filesystem and Slurm fixtures."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = (Path(__file__).resolve().parents[1] / "scripts/external_metadata"
          / "19_clear_stale_xatlas_lock.py")


class LockRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="vc-lock-recovery-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.lock = self.root / "HCT116_filtered_dual_guide_cells.h5ad.writer-lock"
        self.lock.mkdir()
        self.owner = self.lock / "owner_3306736_1234"
        self.record = b"JOB_ID=3306736\nHOST=fixture\nPID=1234\n"
        self.owner.write_bytes(self.record)
        self.partial = self.root / "HCT116_filtered_dual_guide_cells.h5ad.partial"
        self.prefix = b"preserved count data\x00\xff"
        self.partial.write_bytes(self.prefix)
        self.advisory = self.root / "HCT116_filtered_dual_guide_cells.h5ad.lock"
        self.advisory.touch()
        binary = self.root / "bin"
        binary.mkdir()
        for name, key in (("squeue", "QUEUE"), ("sacct", "ACCT")):
            path = binary / name
            path.write_text("#!/usr/bin/env python3\nimport os, sys\n"
                            "key=" + repr(key) + "\n"
                            "if os.environ.get('FAKE_' + key + '_FAIL'): sys.exit(1)\n"
                            "sys.stdout.write(os.environ.get('FAKE_' + key, ''))\n")
            path.chmod(0o755)
        self.env = dict(os.environ, VC_XATLAS_RAW=str(self.root),
                        PATH=str(binary) + os.pathsep + os.environ["PATH"],
                        FAKE_QUEUE="", FAKE_ACCT="3306736|TIMEOUT|\n")

    def run_recovery(self, **changes):
        env = dict(self.env, **changes)
        return subprocess.run([sys.executable, str(SCRIPT), "HCT116", "3306736"],
                              env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True, timeout=5)

    def assert_preserved(self):
        self.assertEqual(self.partial.read_bytes(), self.prefix)
        self.assertTrue(self.advisory.is_file())
        self.assertEqual(self.advisory.stat().st_size, 0)

    def assert_refused(self, **changes):
        result = self.run_recovery(**changes)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertTrue(self.lock.is_dir())
        self.assert_preserved()

    def test_terminal_owner_archived_and_repeat_is_noop(self):
        result = self.run_recovery()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse(self.lock.exists())
        records = list((self.root / "stale_lock_records").rglob("owner_*"))
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0].read_bytes(), self.record)
        self.assertIn("TIMEOUT", (records[0].parent / "verification.txt").read_text())
        self.assert_preserved()
        result = self.run_recovery()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("NO_STALE_LOCK", result.stdout)

    def test_active_owner_is_retained(self):
        self.assert_refused(FAKE_QUEUE="3306736\n")

    def test_queue_failure_is_closed(self):
        self.assert_refused(FAKE_QUEUE_FAIL="1")

    def test_accounting_failure_is_closed(self):
        self.assert_refused(FAKE_ACCT_FAIL="1")

    def test_nonterminal_accounting_is_retained(self):
        self.assert_refused(FAKE_ACCT="3306736|RUNNING|\n")

    def test_other_accounting_job_is_not_accepted(self):
        self.assert_refused(FAKE_ACCT="3316489|FAILED|\n")

    def test_owner_contents_must_match_expected_job(self):
        self.owner.write_text("JOB_ID=9999999\n")
        self.assert_refused()

    def test_unexpected_lock_entries_are_retained(self):
        (self.lock / "unexpected").write_text("keep")
        self.assert_refused()
        self.assertEqual((self.lock / "unexpected").read_text(), "keep")

    def test_owner_symlink_is_not_followed(self):
        self.owner.unlink()
        target = self.root / "outside-record"
        target.write_bytes(self.record)
        self.owner.symlink_to(target)
        self.assert_refused()
        self.assertEqual(target.read_bytes(), self.record)

    def test_lock_directory_symlink_is_not_followed(self):
        target = self.root / "outside-directory"
        self.lock.rename(target)
        self.lock.symlink_to(target, target_is_directory=True)
        result = self.run_recovery()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual((target / self.owner.name).read_bytes(), self.record)
        self.assert_preserved()


if __name__ == "__main__":
    unittest.main()
