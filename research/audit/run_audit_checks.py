"""Replay the independent audits offline, one check at a time.

Default: verify the six reviewed/audit artifacts and run the two independent
exact calculations using the Python standard library. Add --signature for the
first auditor's pinned-key Ed25519 check (cryptography), and --numerical for
its two deterministic numerical probes (NumPy and SciPy). --all runs both.
The archived pre-revision manuscript and verifier are in reviewed/.
"""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
EXPECTED = {
    "reviewed/ule_5x3.tex": "980af2f04710d8ec4f826a8f36bbeb0b7aafc3f1eadc65d63326f4b2db3bf786",
    "reviewed/verify_5x3.py": "13a1d9c9d938b5643de71b9dc28db446751e68977d968004471ad00081a505dc",
    "ule_5x3_signed_audit.md": "1d00192b843182d7e85dbf4fec8dd29b9725c03fdcca780073d4c71c1ad8ec1e",
    "audit_checks.zip": "6df24689c7feaa2ddd34cfca982d77daea6a42f888c35e6d5adae773a693d675",
    "independent_verdict.pdf": "0557a8aa5e02fd2baa90196897f8a163af93a9753257edb22b9b9fb8fc4e733d",
    "check_finite_identities.py": "dbbaa40fdd2ab0de90a600cf513c9207825dd9b223070d6cd491ceb1b1045859",
}


def run(label, program, *args):
    print(label, flush=True)
    environment = os.environ.copy()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                     "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        environment[variable] = "1"
    subprocess.run([sys.executable, "-I", "-B", program, *args], check=True,
                   env=environment)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signature", action="store_true", help="verify the first audit's signature")
    parser.add_argument("--numerical", action="store_true", help="run the two numerical probes")
    parser.add_argument("--all", action="store_true", help="also run the signature and numerical checks")
    options = parser.parse_args()

    for name, expected in EXPECTED.items():
        if hashlib.sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise SystemExit(f"SHA-256 mismatch for {name}")
    print("All six SHA-256 values match the reviewed versions.", flush=True)
    with TemporaryDirectory() as scratch, ZipFile(HERE / "audit_checks.zip") as archive:
        def archived(name):
            path = Path(scratch) / name
            path.write_bytes(archive.read(name))
            return path

        run("First audit: exact class-sum calculation", archived("verify_class_sum.py"))
        run("Second audit: independent finite identities", HERE / "check_finite_identities.py")
        if options.all or options.signature:
            run("First audit: Ed25519 signature", archived("verify_signature.py"),
                HERE / "ule_5x3_signed_audit.md")
        if options.all or options.numerical:
            run("First audit: numerical phase targets", archived("direct_rectangle.py"))
            run("First audit: numerical transported bases", archived("direct_svd.py"))
    print("All requested audit checks passed.")


if __name__ == "__main__":
    main()
