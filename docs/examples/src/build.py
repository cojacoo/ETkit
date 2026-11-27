"""Build notebooks from percent-format sources: replaces '# %% INCLUDE _setup' and
converts with jupytext. Usage: python build.py <out_dir> NN_name.py [...]"""
import sys
from pathlib import Path

import jupytext

src_dir = Path(__file__).parent
setup = (src_dir / "_setup.py").read_text()
out = Path(sys.argv[1])
for name in sys.argv[2:]:
    text = (src_dir / name).read_text().replace("# %% INCLUDE _setup\n", setup)
    nb = jupytext.reads(text, fmt="py:percent")
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    nb.metadata.pop("jupytext", None)
    jupytext.write(nb, out / name.replace(".py", ".ipynb"))
    print("built", name)
