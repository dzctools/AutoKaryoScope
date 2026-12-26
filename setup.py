from pathlib import Path
import re
from setuptools import setup, find_packages

root = Path(__file__).parent
version = re.search(r'__version__ = "([^"]+)"', (root / "synteny_plot/__init__.py").read_text()).group(1)
setup(
    name="AutoKaryoScope", version=version,
    description="Interactive synteny visualization with external SV imports and centromere views",
    long_description=(root / "README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    packages=find_packages(), include_package_data=True,
    package_data={"synteny_plot": ["render_plate.cjs", "assets/complex_focus.html", "assets/centromere_3d/*"]},
    python_requires=">=3.10", install_requires=["moddotplot==1.0.1"],
    extras_require={"plots": ["matplotlib>=3.6", "numpy>=1.23"]},
    entry_points={"console_scripts": ["AutoKaryoScope=synteny_plot.cli:main"]},
)
