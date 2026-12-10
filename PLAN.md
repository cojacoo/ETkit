# Plan

**Aim.** Consolidate evapotranspiration methods, and use them side by side to learn which control limits ET when and where, and
which methods respond as real ET does. What exists is described in the [README](README.md); how it came about in [docs/science.md](docs/science.md).

## Decisions

- Fork of pyet, MIT. The forked modules keep pyet's paths and function names, so that its fixes can be merged.
- The collection is complete enough (2026-12-09). A method is added only if the comparison needs it.
- The core needs numpy, pandas, scipy and xarray; everything else is optional.
- Soil water comes first: it is the gate, the other controls are ranked on either side of it.
- Methods are judged by how they respond, not only by how well they fit.
- Stations are examples for the comparison of methods and data; their own features come second.

## Open

1. **More examples.** Five stations, none windy *and* wet. The importance at DE-Tha and DE-RuS is not yet interpretable.
2. **Threshold from soil texture** (Lehmann & Or 2024): predict the gate without measured ET. Needs the sites' texture.
3. **The optimality model** (Tan et al. 2023) in the comparison of responses.
4. **Results into the registry:** tell users of `et.info(name)` where a method was found to respond well or badly.
5. **CDI** against the maps of the European Drought Observatory.
6. **Release:** first version on PyPI (the workflow `publish.yml` runs when a GitHub release is published).
