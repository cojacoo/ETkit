# Sources and licences of other work

ETkit consolidates many packages and papers. This is the full list of **software** it was built on or checked against; the papers are in the
[bibliography](docs/etkit_references.bib), the **data** and their citations in [docs/data.md](docs/data.md). ETkit itself is MIT-licensed ([LICENSE](LICENSE)).

"Forked" and "adapted" mean that code was taken over; these packages have permissive licences. All others were re-implemented
from publications or used for comparison, and no code of theirs is included. This matters for those under the GPL.

| software | licence | role in ETkit |
|:--|:--|:--|
| [pyet](https://github.com/pyet-org/pyet), M. Vremec, R. A. Collenteur, S. Birk | MIT | **forked**: the starting point, pyet 1.5.0 (`combination`, `temperature`, `radiation`, `meteo_utils`, `rad_utils`, `utils`, their tests, and the first versions of notebooks 01–10) |
| [climate_indices](https://github.com/monocongo/climate_indices), J. Adams | BSD-3-Clause | **adapted**: Palmer's water balance in `indices/drought.py` came, by way of a course module, from this package; the rest of SPI, SPEI and scPDSI has been rewritten. Notice below. |
| [PyETo](https://github.com/woodcrafty/PyETo), M. Richards | BSD-3-Clause | source of the course's Thornthwaite, since rewritten |
| [PT-JPL, PT-JPL-SM, PM-JPL](https://github.com/JPL-Evapotranspiration-Algorithms), NASA JPL | Apache-2.0 | code read to check the equations, MOD16 parameter table |
| [STIC-JPL](https://github.com/JPL-Evapotranspiration-Algorithms/STIC-JPL) | none stated | result table used for comparison |
| [pyTSEB](https://github.com/hectornieto/pyTSEB), H. Nieto | GPL-3 | two-source energy balance; source read to check ours |
| [pyTSEB for Renner et al.](https://github.com/ClaireBrenner/pyTSEB_Renner_et_al2018), C. Brenner (from H. Nieto's pyTSEB) | GPL-3 | reference runs for our TSEB-PT |
| [2018_DiurnalEvaporation](https://github.com/ClaireBrenner/2018_DiurnalEvaporation) and [phaselag](https://github.com/laubblatt/phaselag), M. Renner, C. Brenner et al. | GPL-3 | method of the phase-lag test (Renner et al. 2019) |
| [PyDRGHT](https://github.com/TerziTB/PyDRGHT), T. B. Terzi | MIT | guide for drought events, MSDI, rank-based indices and the log-logistic SPEI; re-implemented |
| R package [SPEI](https://cran.r-project.org/package=SPEI), S. Beguería and S. M. Vicente-Serrano | GPL (≥ 2) | treatment of hot months in Thornthwaite |
| [geeet](https://github.com/kaust-halo/geeet), KAUST | MIT | surveyed for PT-JPL and TSEB |
| [MARRMoT](https://github.com/wknoben/MARRMoT), W. Knoben et al. | GPL-3 | equations of the bucket stress functions, as published (Knoben et al. 2019) |
| R package [Evapotranspiration](https://cran.r-project.org/package=Evapotranspiration), D. Guo et al. | GPL (≥ 2) | benchmark values and the description of Morton's models |
| R package [scPDSI](https://cran.r-project.org/package=scPDSI), R. Zhong et al. | GPL-3 | results compared; source not read |

ETkit runs on numpy, pandas, scipy and xarray; the interface follows scikit-learn.

## climate_indices

BSD-3-Clause License

Copyright 2017, James Adams

Redistribution and use in source and binary forms, with or without modification, are permitted provided
that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of conditions
and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions
and the following disclaimer in the documentation and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse
or promote products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED
WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED
OF THE POSSIBILITY OF SUCH DAMAGE.
