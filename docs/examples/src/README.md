# Notebook sources

The example notebooks in `docs/examples` are generated from these readable
[jupytext](https://jupytext.readthedocs.io) percent scripts. `_setup.py` is the common setup cell
(puts the repository on `sys.path`, imports, plotly style); `# %% INCLUDE _setup` marks where it goes.

Edit a script, then rebuild and execute (with the course venv activated):

```
cd docs/examples
python src/build.py . 05_example_calibration.py
jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=300 05_example_calibration.ipynb
```

Conventions for all notebooks: plotly figures; one "Your choices" cell with every adjustable
setting; small cells with a short *why* before and *what to look for* after; exercises at the end.
