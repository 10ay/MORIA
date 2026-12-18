import subprocess
from pathlib import Path

from setuptools import setup
from setuptools.command.build_py import build_py as _build_py


class build_py(_build_py):
    """
    Compile rst1pass.e (Jay Anderson's star finder for Roman) when MORIA is
    installed with  pip install -e .
    rst1pass needs Jay's ASDF reader in fortran_compile/rst1pass/02.ASDF_TOOLS/
    (the same command as fortran_compile/rst1pass/go_gfortran).
    The other Fortran programs of the Roman pipeline are in scripts/ of
    LFA_TEMPLATE_noData and are compiled when their step runs.
    """

    def run(self):
        here = Path(__file__).parent
        fortran_folder = here / "src" / "moria" / "fortran_compile"
        asdf_tools = "rst1pass/02.ASDF_TOOLS"
        subprocess.run(
            ["gfortran", "rst1pass.F", "-o", "rst1pass.e",
             f"{asdf_tools}/asdf_uncompress_lz4_f90.f90",
             f"{asdf_tools}/asdf_uncompress_lz4_c.c",
             f"{asdf_tools}/readasdf_r4.f"],
            cwd=fortran_folder,
            check=True,
        )
        # then the normal build
        super().run()


setup(cmdclass={"build_py": build_py})
