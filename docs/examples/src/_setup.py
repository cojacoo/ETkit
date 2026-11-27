# %% [markdown]
# ## 0 Setup
#
# The notebooks live in `docs/examples`, the package in the repository root.
# The first lines find that root and put it on Python's search path, so
# `import etkit` works **without installing** ETkit.

# %%
import sys
from pathlib import Path

# the first parent folder that contains etkit/__init__.py is the repository root
REPO = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p / "etkit" / "__init__.py").exists())
sys.path.insert(0, str(REPO))

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import plotly.io as pio

import etkit as et

pio.renderers.default = "plotly_mimetype+notebook_connected"  # interactive in JupyterLab, VS Code and classic Jupyter
pio.templates.default = "plotly_white"
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
pio.templates["plotly_white"].layout.colorway = COLORS
DATA = REPO / "docs" / "examples" / "data"
print(f"ETkit {et.__version__} loaded from {Path(et.__file__).parent}")
