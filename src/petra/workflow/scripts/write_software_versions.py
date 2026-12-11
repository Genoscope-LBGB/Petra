import re
import shlex
import shutil
import subprocess
import traceback
from collections.abc import Callable
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

NOT_FOUND = "not found"
_VERSION_PATTERN = re.compile(r"v?(\d+(?:\.\d+)+)")
# Whokaryote has no --version option, so its version is read from the package
# metadata, with the Python interpreter that runs whokaryote.py.
_PACKAGE_VERSION_CODE = (
    "from importlib.metadata import version; print(version('whokaryote'))"
)


def _run(command: list[str]) -> str:
    process = subprocess.run(command, capture_output=True, text=True, check=False)
    return process.stdout + process.stderr


def _parse(output: str, pattern: re.Pattern[str] = _VERSION_PATTERN) -> str:
    """Return the version found in a tool's output, or its first line if none."""
    match = pattern.search(output)
    if match:
        return match.group(1)
    first_line = next((line.strip() for line in output.splitlines() if line.strip()), "")
    return first_line.replace("\t", " ") or "unknown"


def _diamond_version() -> str:
    return _parse(_run(["diamond", "version"]))


def _infernal_version() -> str:
    return _parse(
        _run(["cmscan", "-h"]), re.compile(r"INFERNAL\s+(\d+(?:\.\d+)+)")
    )


def _blast_version() -> str:
    return _parse(_run(["blastn", "-version"]))


def _pyrodigal_version() -> str:
    return _parse(_run(["pyrodigal", "--version"]))


def _whokaryote_interpreter(script: Path) -> list[str] | None:
    """Find the command running a Python script, following one shell wrapper.

    The container installs whokaryote.py as a shell wrapper that execs the real
    script from its own conda environment.
    """
    for _ in range(2):
        with script.open(encoding="utf-8", errors="replace") as handle:
            first_line = handle.readline()
            rest = handle.read()
        if not first_line.startswith("#!"):
            return None
        interpreter = shlex.split(first_line[2:])
        if any(Path(part).name.startswith("python") for part in interpreter):
            return interpreter
        wrapped = re.search(r"\bexec\s+(\S*whokaryote\.py)\b", rest)
        if wrapped is None:
            return None
        script = Path(wrapped.group(1))
        if not script.is_file():
            return None
    return None


def _whokaryote_version() -> str:
    interpreter = _whokaryote_interpreter(Path(shutil.which("whokaryote.py")))
    if interpreter is None:
        return "unknown"
    return _parse(_run([*interpreter, "-c", _PACKAGE_VERSION_CODE]))


# Tool name, executable looked up on PATH, version reader.
TOOLS: tuple[tuple[str, str, Callable[[], str]], ...] = (
    ("diamond", "diamond", _diamond_version),
    ("infernal", "cmscan", _infernal_version),
    ("blast", "blastn", _blast_version),
    ("pyrodigal", "pyrodigal", _pyrodigal_version),
    ("whokaryote", "whokaryote.py", _whokaryote_version),
)


def write_software_versions(destination: Path) -> None:
    """Write one ``tool<TAB>version`` line per tool, without a header.

    A tool missing from PATH is reported as "not found" rather than failing the
    run, since some tools are only used by optional analyses.
    """
    lines = []
    for name, executable, read_version in TOOLS:
        version = read_version() if shutil.which(executable) else NOT_FOUND
        print(f"{name}: {version}")
        lines.append(f"{name}\t{version}\n")
    destination.write_text("".join(lines), encoding="utf-8")


if "snakemake" in globals():
    workflow = globals()["snakemake"]
    log_path = Path(workflow.log[0])
    with (
        log_path.open("w", encoding="utf-8") as log_handle,
        redirect_stdout(log_handle),
        redirect_stderr(log_handle),
    ):
        try:
            write_software_versions(Path(workflow.output.versions))
        except Exception:
            traceback.print_exc()
            raise
