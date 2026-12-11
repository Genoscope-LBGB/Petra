import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

SCRIPTS_DIRECTORY = (
    Path(__file__).resolve().parents[1] / "src" / "petra" / "workflow" / "scripts"
)
sys.path.insert(0, str(SCRIPTS_DIRECTORY))

from write_software_versions import write_software_versions

# What each tool prints in the Petra image, trimmed to the lines that matter.
_TOOLS = {
    "diamond": 'echo "diamond version 2.2.8"',
    "cmscan": (
        'echo "# cmscan :: search sequence(s) against a CM database"\n'
        'echo "# INFERNAL 1.1.5 (Sep 2023)"'
    ),
    "blastn": (
        'echo "blastn: 2.17.0+"\n'
        'echo " Package: blast 2.17.0, build Aug 22 2026 11:52:50"'
    ),
    "pyrodigal": 'echo "pyrodigal v3.7.1"',
}


class WriteSoftwareVersionsTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.bin = self.directory / "bin"
        self.bin.mkdir()
        self.destination = self.directory / "software.versions"

    def _executable(self, path: Path, content: str) -> None:
        path.write_text(content, encoding="utf-8")
        path.chmod(path.stat().st_mode | stat.S_IXUSR)

    def _install_tools(self) -> None:
        for name, body in _TOOLS.items():
            self._executable(self.bin / name, f"#!/bin/sh\n{body}\n")

    def _install_whokaryote(self) -> None:
        """Mimic the container: a shell wrapper execs the script of another env."""
        environment = self.directory / "whokaryote-env"
        environment.mkdir()
        self._executable(
            environment / "python",
            "#!/bin/sh\n"
            'case "$2" in *whokaryote*) echo 1.1.2 ;; *) exit 1 ;; esac\n',
        )
        self._executable(
            environment / "whokaryote.py",
            f"#!{environment / 'python'}\nprint('whokaryote')\n",
        )
        self._executable(
            self.bin / "whokaryote.py",
            f'#!/bin/sh\nPATH="{environment}:$PATH" '
            f'exec {environment / "whokaryote.py"} "$@"\n',
        )

    def _write(self) -> list[str]:
        with mock.patch.dict(os.environ, {"PATH": str(self.bin)}):
            write_software_versions(self.destination)
        return self.destination.read_text(encoding="utf-8").splitlines()

    def test_writes_one_tool_and_version_per_line_without_header(self) -> None:
        self._install_tools()
        self._install_whokaryote()

        self.assertEqual(
            self._write(),
            [
                "diamond\t2.2.8",
                "infernal\t1.1.5",
                "blast\t2.17.0",
                "pyrodigal\t3.7.1",
                "whokaryote\t1.1.2",
            ],
        )

    def test_reports_tools_missing_from_path(self) -> None:
        self._install_tools()
        (self.bin / "cmscan").unlink()

        lines = self._write()

        self.assertIn("infernal\tnot found", lines)
        self.assertIn("whokaryote\tnot found", lines)
        self.assertIn("diamond\t2.2.8", lines)

    def test_keeps_the_first_line_when_no_version_number_is_printed(self) -> None:
        self._install_tools()
        self._executable(self.bin / "diamond", "#!/bin/sh\necho 'no\tversion here'\n")

        self.assertIn("diamond\tno version here", self._write())


if __name__ == "__main__":
    unittest.main()
