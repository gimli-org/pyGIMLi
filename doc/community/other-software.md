# Software built upon pyGIMLi

This section highlights research software and tools that are built upon pyGIMLi. These projects demonstrate how the library or specific components of it are used in more domain-specific or user-friendly GUI-based software packages.

## custEM <a href="https://gitlab.com/Rochlitz.R/custEM" title="GitLab Repository"><i class="fa-brands fa-gitlab"></i></a>

An open-source Python toolkit for customizable 3D finite-element modeling of controlled-source electromagnetic (CSEM) data. Built on FEniCS, it integrates with pyGIMLi for 3D inversion of CSEM data and supports marine, land-based, airborne, and mixed EM scenarios.

> Rochlitz, R., Skibbe, N. & Günther, T. (2019). custEM: Customizable finite-element simulation of complex controlled-source electromagnetic data. *Geophysics*, 84(2), F17–F33. [DOI: 10.1190/geo2018-0208.1](https://doi.org/10.1190/geo2018-0208.1)

## FDIP <a href="https://github.com/TUBAF-EM/FDIP" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

Frequency-Domain Induced-Polarization data processing and inversion. Built on to of pyGIMLi's ERT module and the SIPSpectrum class, but designed for analysing spectral information from field SIP data. 

> Günther, T. & Martin, T. (2016): Spectral two-dimensional inversion of frequency-domain induced polarisation data from a mining slag heap. *Journal of Applied Geophysics* 135, 436-448, [doi:10.1016/j.jappgeo.2016.01.008](https://doi.org/10.1016/j.jappgeo.2016.01.008).

## TDIP <a href="https://github.com/TUBAF-EM/TDIP" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

Time-Domain Induced-Polarization data processing and inversion. Built on to of pyGIMLi's ERT module, but designed for analysing spectral information from field time-domain IP data. 

> Martin, T., Günther, T., Orozco, A.F. & Dahlin, T. (2020): Evaluation of spectral induced polarization field measurements in time and frequency domain, *J. Appl. Geophys.* 180, 104141, [doi:10.1016/j.jappgeo.2020.104141](https://doi.org/10.1016/j.jappgeo.2020.104141).

## formikoj <a href="https://github.com/geophilik/formikoj" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

A flexible open-source library for managing and processing geophysical data in environmental and engineering investigations. Provides seismic waveform modeling and refraction processing capabilities, combining modeling and processing tasks in a single workflow with pyGIMLi integration for inversion.

> Steiner, M. & Flores Orozco, A. (2023). formikoj: A flexible library for data management and processing in geophysics—Application for seismic refraction data. *Computers & Geosciences*, 176, 105339. [DOI: 10.1016/j.cageo.2023.105339](https://doi.org/10.1016/j.cageo.2023.105339)

## four-phase-inversion <a href="https://github.com/florian-wagner/four-phase-inversion" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

An open-source research code for petrophysical joint inversion of seismic refraction and electrical resistivity data to quantitatively image water, ice, air, and rock contents in permafrost systems. The inversion framework is entirely built on pyGIMLi.

> Wagner, F.M., Mollaret, C., Günther, T., Kemna, A. & Hauck, C. (2019). Quantitative imaging of water, ice, and air in permafrost systems through petrophysical joint inversion of seismic refraction and electrical resistivity data. *Geophysical Journal International*, 219(3), 1866–1875. [DOI: 10.1093/gji/ggz402](https://doi.org/10.1093/gji/ggz402)

## MC_RB_EM_1D

Software for estimation of electrical conductivity models using multi-coil rigid-boom electromagnetic induction measurements. Evaluates the well-posedness of inverse problems for layered conductivity models.

> Carrizo Mascarell, M., Werthmüller, D. & Slob, E. (2024). Estimation of electrical conductivity models using multi-coil rigid-boom electromagnetic induction measurements. *Computers & Geosciences*, 193, 105732. [DOI: 10.1016/j.cageo.2024.105732](https://doi.org/10.1016/j.cageo.2024.105732)

## PyCKSTER <a href="https://gitlab.in2p3.fr/metis-geophysics/pyckster" title="GitLab Repository"><i class="fa-brands fa-gitlab"></i></a>

An open-source PyQt5 GUI for processing and analysis of active near-surface seismic data, focused on interactive traveltime picking and surface-wave dispersion analysis. Reads and writes SEG2, SEGY and Seismic Unix formats and performs traveltime tomography directly through pyGIMLi.

> Pasquet, S. (2026). PyCKSTER: An open-source Python tool for interactive processing and analysis of active near-surface seismic data. *EGU General Assembly 2026*, Vienna, Austria, EGU26-5021. [DOI: 10.5194/egusphere-egu26-5021](https://doi.org/10.5194/egusphere-egu26-5021)

## PyMERRY <a href="https://github.com/RodolpheCattin/PyMERRY" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

A post-processing tool for electrical resistivity tomography (ERT) that computes a data-coverage mask and evaluates resistivity uncertainties to support the reliable interpretation of inverted ERT images. Designed to work with 2D models produced by pyGIMLi and other ERT codes.

> Gautier, M., Gautier, S. & Cattin, R. (2023). PyMERRY: A Python solution for an improved interpretation of electrical resistivity tomography images. *Geophysics*, 89(1), F23–F39. [DOI: 10.1190/geo2023-0105.1](https://doi.org/10.1190/geo2023-0105.1)

## PyRefra <a href="https://github.com/HZeyen/PyRefra" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

Open-source Python software for display, processing, and picking of near-surface refraction seismic data with tomographic modeling. Integrates with pyGIMLi for travel-time tomographic inversion.

> Zeyen, H. & Léger, E. (2024). PyRefra: Refraction seismic data treatment and inversion. *Computers & Geosciences*, 185, 105556. [DOI: 10.1016/j.cageo.2024.105556](https://doi.org/10.1016/j.cageo.2024.105556)

## Refrapy <a href="https://github.com/viictorjs/Refrapy" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

An open-source Python package for seismic refraction data analysis. Provides basic waveform processing, first break picking, and inversion through time-terms analysis or travel-time tomography via GUI interaction.

> Guedes, V.J.C.B., Maciel, S.T.R. & Rocha, M.P. (2022). Refrapy: A Python program for seismic refraction data analysis. *Computers & Geosciences*, 159, 105020. [DOI: 10.1016/j.cageo.2021.105020](https://doi.org/10.1016/j.cageo.2021.105020)

## SardineReborn <a href="https://github.com/hadrienmichel/SardineReborn" title="GitHub Repository"><i class="fa-brands fa-github"></i></a>

A Python/PyQt5 GUI application for seismic refraction data display, picking, forward modeling, and travel-time tomography inversion via pyGIMLi. Oriented toward teaching and exploratory workflows; reads standard seismic formats (SEG2, SEGY) through ObsPy.

> Michel, H. (2025). Sardine Reborn. Zenodo. [DOI: 10.5281/zenodo.15089167](https://doi.org/10.5281/zenodo.15089167)

## IndieML VES <a href="https://github.com/ezchx/indieml-ves" title="GitLab Repository"><i class="fa-brands fa-gitlab"></i></a>

An open-source Python toolkit and web service for 1D Vertical Electrical Sounding (VES) forward modeling and Occam inversion. Built on FastAPI and pyGIMLi's `VESRhoModelling`, it provides a browser interface, public REST API, and remote Model Context Protocol (MCP) server supporting Schlumberger and Wenner arrays with Morozov discrepancy auto-regularization and sensitivity envelopes.

## geoelec <a href="https://gitlab.com/pbo_gitlab/teaching/electrical/geoelec" title="GitLab Repository"><i class="fa-brands fa-gitlab"></i></a>

A pair of open-source PyQt5 GUIs for teaching DC resistivity methods to students in geotechnical engineering (Bachelor and Master levels), with features unlocked step by step by course level. geoelec-ert handles 2D electrical resistivity tomography: it loads data, filters it interactively, runs inversions with pyGIMLi's `ERTManager`, and shows coverage, sensitivity and depth-of-investigation (DOI) maps. geoelec-ves handles 1D vertical electrical sounding (Schlumberger and Wenner): it joins segments with different MN spacings, compares layered models through pyGIMLi's `VESModelling`, and runs Marquardt inversion. Hovering a point shows the current lines and the measurement's sensitivity.

> Bottelin, P. (2026). geoelec: teaching GUIs for DC resistivity (2D ERT and 1D VES), based on pyGIMLi. Zenodo. [DOI: 10.5281/zenodo.25384346](https://doi.org/10.5281/zenodo.25384346)

## SeisManta <a href="https://gitlab.com/pbo_gitlab/teaching/seismology/seismanta" title="GitLab Repository"><i class="fa-brands fa-gitlab"></i></a>

An open-source PyQt5 GUI for teaching seismic refraction, derived from PyRefra (listed above). It reads SEG2 and SEG-Y data, filters and picks first arrivals (manual, STA/LTA, correlation) and interprets them with intercept times, plus-minus (two or three layers), GRM and time terms, with features unlocked by course level. Travel-time tomography runs through pyGIMLi's `TravelTimeManager`, with ray-coverage and misfit displays.

> Bottelin, P. (2026). SeisManta: refraction seismic data treatment, interpretation and tomography for teaching. Zenodo. [DOI: 10.5281/zenodo.25380914](https://doi.org/10.5281/zenodo.25380914)

---

```{note}
Miss your software in this list? Send the reference to [mail@pygimli.org](mailto:mail@pygimli.org) or [add it directly here](https://github.com/gimli-org/gimli/edit/dev/doc/community/other-software.md).
```
