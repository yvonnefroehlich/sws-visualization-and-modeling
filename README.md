# Visualization and Modeling of Shear Wave Splitting
[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.7213156-blue)](https://doi.org/10.5281/zenodo.7213156)

MATLAB and Python code for visualization and modeling of shear wave splitting observations:

- Optimized for the output of _SplitLab_ ([**_Wüstefeld et al. 2008_**](https://doi.org/10.1016/j.cageo.2007.08.002)) and
  [_StackSplit_](https://github.com/michaelgrund/stacksplit) ([**_Grund 2017_**](https://doi.org/10.1016/j.cageo.2017.04.015)).
- The modeling routine is applicable for the _energy minimization_ method ([**_Silver, Chan 1991_**](https://doi.org/10.1029/91JB00899)).
- Extended and strongly modified from [sws_tools](https://github.com/michaelgrund/sws_tools) by [Michael Grund](https://github.com/michaelgrund).

>[!NOTE]
> * Scripts are available up on acceptance of the related publication.
> * Updates regarding the new alias system and high-level methods will be made over time.
> * No AI tools or agents are used to develop these contents.


## Content

_Example figures_: Generated with the provided [test data](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/tree/main/000_test_data)

- **[001_stereoplot](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/tree/main/001_stereoplot#001_stereoplot)** (MATLAB)
- **[002_visualization](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/tree/main/002_visualization#002_visualization)** (mainly Python, MATLAB)
- **[003_modeling](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/tree/main/003_modeling#003_modeling)** (MATLAB)

![](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/raw/main/_images/000_repo_readme_image.png)


## Citation

If you make use of this material, please acknowledge the relating publications in which framework these functions were implemented:

**Peer-reviewed journal articles**
- [**_Fröhlich Y, Grund M, Ritter J R R (2024)_**](https://doi.org/10.1093/gji/ggae245).
  Lateral and vertical variations of seismic anisotropy in the lithosphere-asthenosphere system underneath Central Europe from long-term splitting measurements.
  *Geophysical Journal International*, 239(1):112-135.
  https://doi.org/10.1093/gji/ggae245.
- [**_Ritter J R R, Fröhlich Y, Sanz Alonso Y, Grund M (2022)_**](https://doi.org/10.1007/s10950-022-10112-w).
  Short-scale laterally varying SK(K)S shear wave splitting at BFO, Germany – implications for the determination of anisotropic structures.
  *Journal of Seismology*, 26:1137-1156.
  https://doi.org/10.1007/s10950-022-10112-w, correction https://doi.org/10.1007/s10950-023-10136-w.

**Doctoral studies**
- [**_Fröhlich Y (2025a)_**](https://doi.org/10.5445/IR/1000183786).
  Shear wave splitting analysis of long-term data: Anisotropy studies in the Upper Rhine Graben area, Central Europe.
  Dissertation, *Karlsruhe Institute of Technology, Geophysical Institute*.
  https://doi.org/10.5445/IR/1000183786.
- [**_Fröhlich Y (2025b)_**](https://doi.org/10.5281/zenodo.15982580).
  Shear wave splitting analysis of long-term data: Anisotropy studies in the Upper Rhine Graben area, Central Europe.
  Disputation, *Karlsruhe Institute of Technology, Geophysical Institute*.
  https://doi.org/10.5281/zenodo.15982580.
- [**_Fröhlich Y (2026a)_**](https://doi.org/10.5281/zenodo.15836682).
  Geophysical Visualizations. *Zenodo*.
  https://doi.org/10.5281/zenodo.15836682.
- [**_Fröhlich Y (2026b)_**](https://doi.org/10.5281/zenodo.15641348).
  Geophysical Animations. *Zenodo*.
  https://doi.org/10.5281/zenodo.15641348.

**Presentations**
- [**_Fröhlich Y (2026e)_**](https://doi.org/10.5281/zenodo.20441410).
  Resolving upper mantle anisotropy in 3-D from long-term data: A case study in the Upper Rhine Graben area, Central Europe.
  *Workshop Integrating Seismic Anisotropy, Geodynamics, and Rock Deformation*, St. Louis.
  https://doi.org/10.5281/zenodo.20441410.
- [**_Fröhlich Y (2026d)_**](https://doi.org/10.5281/zenodo.18524089).
  Modeling shear wave splitting observations: Long-term data have the better idea.
  *Annual Meeting of the German Geophysical Society*, Münster, Germany.
  https://doi.org/10.5281/zenodo.18524089.
- [**_Fröhlich Y, Ritter J R R (2024)_**](https://doi.org/10.5281/zenodo.14510992).
  Vertical and Small-scale Lateral Varying Seismic Anisotropy in the Upper Mantle Underneath the Upper Rhine Graben, Central Europe.
  *Annual Meeting of the American Geophysical Union*, Washington D.C..
  Division Session Exploring Innovations and New Directions in Seismic Anisotropy and Attenuation: Observations, Models, and Experiments I Oral, DI21A-02.
  [Abstract ID 1578275](https://agu.confex.com/agu/agu24/meetingapp.cgi/Paper/1578275).
  https://doi.org/10.5281/zenodo.14510992.


## Requirements

_Tested with_: R2022a, R2021a,b under Linux and Windows

- **MATLAB**: Forward calculation
  - Deep Learning Toolbox
  - Mapping Toolbox
  - [_MATLAB Seismic Anisotropy Toolkit_ (MSAT)](https://www1.gly.bris.ac.uk/MSAT/) ([**_Walker, Wookey 2012_**](https://doi.org/10.1016/j.cageo.2012.05.031))
- **Data**: Shear wave splitting observations
  - Output *.txt files (_nulls_, _splits_) of _SplitLab_ version 1.5.0 ([**_Wüstefeld et al. 2008_**](https://doi.org/10.1016/j.cageo.2007.08.002)) or 1.2.1 (**_Porritt 2014_**)
  - Output *.mat structure and *.txt files (STACK, SIMW) of _StackSplit_ ([**_Grund 2017_**](https://doi.org/10.1016/j.cageo.2017.04.015))
- **Colormaps** (optional): Color-coding of the fast polarization direction and the root mean square error
  - [MatPlotLib Perceptually Uniform Colormaps](https://de.mathworks.com/matlabcentral/fileexchange/62729-matplotlib-perceptually-uniform-colormaps)\
    version v2.1.3, MATLAB File Exchange, last access 2022 June 26
  - [crameri perceptually uniform scientific colormaps](https://de.mathworks.com/matlabcentral/fileexchange/68546-crameri-perceptually-uniform-scientific-colormaps)\
    version v1.09, MATLAB File Exchange, last access 2023 April 10; based on [**_Crameri (2021)_**](https://zenodo.org/record/5501399)
  - [cmocean perceptually-uniform colormaps](https://de.mathworks.com/matlabcentral/fileexchange/57773-cmocean-perceptually-uniform-colormaps)\
    version v2.02, MATLAB File Exchange, last access 2022 June 18; based on [**_Thyng et al. (2016)_**](https://dx.doi.org/10.5670/oceanog.2016.66)


## Releases

| Release | Zenodo DOI | Publication | RADAR4KIT dataset |
| --- | --- | --- | --- |
| dev <br> [main branch](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/tree/main) |  |  |  |
| [v2.0](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/releases/tag/v2.0) | [![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.13799086-blue)](https://doi.org/10.5281/zenodo.13799086) | [**_Fröhlich (2025a)_**](https://doi.org/10.5445/IR/1000183786), <br> [**_Fröhlich et al. (2024)_**](https://doi.org/10.1093/gji/ggae245) | https://dx.doi.org/10.35097/685 |
| [v1.0](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/releases/tag/v1.0) | [![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.7213157-blue)](https://doi.org/10.5281/zenodo.7213157) | [**_Ritter et al. (2022)_**](https://doi.org/10.1007/s10950-022-10112-w) | https://dx.doi.org/10.35097/684 |

For details of the individual releases as well as for changes and differences compared to [sws_tools](https://github.com/michaelgrund/sws_tools)
by [Michael Grund](https://github.com/michaelgrund) see the [changelog](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/blob/main/changelog.md).


## Known Issues

- Modeling of multi-event analysis: Only using either STACK or SIMW results is supported
- Model parameter distribution for T1: Under development, not fully tested
- Synthetic stereoplot for T1 and H2: Backazimuths of predicted nulls are partly wrong
- Synthetic stereoplot for T1: Gray arrow is partly not exactly placed in the center


## Contributing

For bug reports, suggestions or recommendations feel free to [open an issue](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/issues) or
[submit a pull request](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/pulls) directly here on
[GitHub](https://github.com/yvonnefroehlich/sws-visualization-and-modeling/tree/main). _Fully AI-generated contents are **not** welcome!_


## Related topics

| Software | Language | Description | Author |
| --- | --- | --- | --- |
| [MSAT](https://github.com/andreww/MSAT)                | MATLAB | Toolkit for the analysis of elastic and seismic anisotropy                | A&nbsp;M&nbsp;Walker,&nbsp;J&nbsp;Wookey |
| [PyDRex](https://github.com/seismic-anisotropy/PyDRex) | Python | Simulate crystallographic preferred orientation evolution in polycrystals | L Bilton, T Duvernay |
| [PyRaysum](https://github.com/paudetseis/PyRaysum)     | Python | Software for modeling ray-theoretical body-wave propagation               | W Bloch, P Audet     |


## References

**Shear wave splitting**
- [**_Bowman J R, Ando M (1987)_**](https://doi.org/10.1111/j.1365-246X.1987.tb01367.x).
  Shear-wave splitting in the upper-mantle wedge above the Tonga subduction zone.
  *Geophysical Journal International*, 88(1):25-41.
  https://doi.org/10.1111/j.1365-246X.1987.tb01367.x.
- [**_Grund M (2017)_**](https://doi.org/10.1016/j.cageo.2017.04.015).
  StackSplit - a plugin for multi-event shear wave splitting analyses in SplitLab.
  *Computers & Geosciences*, 105:43-50.
  https://doi.org/10.1016/j.cageo.2017.04.015.
- **_Porritt R W (2014)_**. SplitLab version 1.2.1.
  available at https://robporritt.wordpress.com/software.
- [**_Restivo A, Helffrich G (1999)_**](https://doi.org/10.1046/j.1365-246x.1999.00845.x).
  Teleseismic shear wave splitting measurements in noisy environments.
  *Geophysical Journal International*, 137:821-830.
  https://doi.org/10.1046/j.1365-246x.1999.00845.x.
- [**_Roy C, Winter A, Ritter J R R, Schweitzer J (2017)_**](https://doi.org/10.1093/gji/ggw470).
  On the improvement of SKS splitting measurements by the Simultaneous Inversion of Multiple Waveforms (SIMW).
  *Geophysical Journal International*, 208:1508-1523.
  https://doi.org/10.1093/gji/ggw470.
- [**_Silver P G, Chan W W (1991)_**](https://doi.org/10.1029/91JB00899).
  Shear wave splitting and subcontinental mantle deformation.
  *Journal of Geophysical Research*, 96(B10):16429-16454.
  https://doi.org/10.1029/91JB00899.
- [**_Walker A M, Wookey J (2012)_**](https://doi.org/10.1016/j.cageo.2012.05.031).
  MSAT — A new toolkit for the analysis of elastic and seismic anisotropy.
  *Computer & Geosciences*, 49:81-90.
  https://doi.org/10.1016/j.cageo.2012.05.031.
  available at https://www1.gly.bris.ac.uk/MSAT/, https://github.com/andreww/MSAT.
- [**_Wolfe C J, Silver P G (1998)_**](https://doi.org/10.1029/97JB02023).
  Seismic anisotropy of oceanic upper mantle: Shear wave splitting methodologies and observations.
  *Journal of Geophysical Research: Solid Earth*, 103(B1):749-771.
  https://doi.org/10.1029/97JB02023.
- [**_Wüstefeld A, Bokelmann G, Zaroli C, Barruol G (2008)_**](https://doi.org/10.1016/j.cageo.2007.08.002).
  SplitLab: A shear-wave splitting environment in Matlab.
  *Computers & Geosciences*, 34(5):515-528.
  https://doi.org/10.1016/j.cageo.2007.08.002.

**PyGMT and GMT**
- [**_Tian D, Fröhlich Y, Leong W J, Grund M, Schlitzer W, Jones M, Uieda L, Luis J M F (2026)_**](https://doi.org/10.1029/2026GC013105).
  PyGMT: Bridging Python and the Generic Mapping Tools for Geospatial Visualization and Analysis.
  *Geochemistry, Geophysics, Geosystems*, 27(7), e2026GC013105.
  https://doi.org/10.1029/2026GC013105.
- [**_Tian D, Leong W J, Fröhlich Y, Grund M, Schlitzer W, Jones M, Toney L, Yao J, Tong J-H, Mage Y, Materna K, Belem A, Newton T, Anant A, Ziebarth M, Quinn J, He X, Uieda L, Wessel P (2024)_**](https://doi.org/10.5281/zenodo.19398871).
  PyGMT: A Python interface for the Generic Mapping Tools, version v0.19.0.
  *Zenodo*. https://doi.org/10.5281/zenodo.19398871 (v0.19.0), https://doi.org/10.5281/zenodo.3781524 (all versions / latest version).
- [**_Wessel P, Luis J F, Uieda L, Scharroo R, Wobbe F, Smith W H F, Tian D (2019)_**](https://doi.org/10.1029/2019GC008515).
  The Generic Mapping Tools version 6.
  *Geochemistry, Geophysics, Geosystems*, 20(11):5556-5564.
  https://doi.org/10.1029/2019GC008515.
- [**_Wessel P, Luis J F, Uieda L, Scharroo R, Wobbe F, Smith W H F, Tian D, Jones M, Esteban F, Fröhlich Y (2025)_**](https://doi.org/10.5281/zenodo.16448627).
  The Generic Mapping Tools, version 6.6.0.
  *Zenodo*. https://doi.org/10.5281/zenodo.16448627 (6.6.0), https://doi.org/10.5281/zenodo.3407865 (all versions / latest version).

**Colormaps**
- [**_Crameri F (2021)_**](https://zenodo.org/record/5501399).
  Scientific colour maps, version 7.0.1. *Zenodo*. https://www.fabiocrameri.ch/colourmaps.php.
  https://zenodo.org/record/5501399.
- [**_Thyng K M, Greene C A, Hetland R D, Zimmerle H M, DiMarco S F (2016)_**](https://dx.doi.org/10.5670/oceanog.2016.66).
  True colors of oceanography: Guidelines for effective and accurate colormap selection.
  *Oceanography*, 29(3)9-13.
  https://dx.doi.org/10.5670/oceanog.2016.66.


## Funding

The presented research and YF received support from various sources:

- [Graduate Funding from the German States](https://www.khys.kit.edu/english/graduate_funding.php) (scholarship)
- [NSF EAR-1948602](https://www.nsf.gov/awardsearch/show-award/?AWD_ID=1948602) (travel support to
  [AGU24](https://www.agu.org/annual-meeting-2024))
- [DFG project 521545943](https://gepris.dfg.de/gepris/projekt/521545943?language=en) (research assistant within
  [DFG Priority Program DeepDyn SPP 2404 – 500707704](https://www.geo.lmu.de/deepdyn/en/))
- [NSF EAR-2153910](https://www.nsf.gov/awardsearch/show-award?AWD_ID=2153910) (travel support to
  [workshop Integrating Seismic Anisotropy, Geodynamics, and Rock Deformation](https://sites.wustl.edu/anisotropy))
