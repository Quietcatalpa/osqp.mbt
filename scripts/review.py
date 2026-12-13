"""Exercise the real CLI and the browser entry point. No pip or npm packages."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "quickstart"


def invoke(*command, success=True):
    result = subprocess.run(command, cwd=ROOT, encoding="utf-8", errors="replace",
                            capture_output=True, timeout=180)
    if (result.returncode == 0) != success:
        raise RuntimeError(f"{command} exited {result.returncode}\n"
                           f"{result.stdout[:500]}\n{result.stderr[-1500:]}")
    return result.stdout


def check(args, expected, success=True):
    output = invoke("moon", "run", "--frozen", "cmd/main", "--", *args, success=success)
    if not (output == expected if success else output.startswith(expected)):
        raise ValueError(f"Unexpected result for {args}\n{output[:500]}")


def main():
    args = (EXAMPLE / "request.txt").read_text(encoding="utf-8").split()
    reference = (EXAMPLE / "expected_output.txt").read_text(encoding="utf-8")
    invoke("moon", "check", "--deny-warn")
    invoke("moon", "fmt", "--check")
    check(args, reference)
    if not invoke("moon", "run", "--frozen", "cmd/main", "--", "--help").startswith("usage:"):
        raise ValueError("Missing CLI help")
    check(["--bad-input"], "error:", False)
    missing = ["absent-review-input.invalid" if s.startswith("examples/quickstart/")
               else s for s in args]
    check(missing, "error: cannot read absent-review-input.invalid", False)
    print("PASS  CLI output, help, invalid option and missing file", flush=True)
    invoke("moon", "build", "--frozen", "--target", "js", "--release", "examples/browser")
    print(invoke("node", "scripts/review.mjs"), end="")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
        sys.exit(f"Review failed: {exc}")
