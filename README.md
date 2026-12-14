gtBurst is a python GUI (Graphical User Interface) which can be used to analyze
Gamma-ray Bursts and Solar Flares observed by the instruments onboard the NASA
Fermi satellite (formerly known as GLAST).

IMPORTANT: gtburst is now part of the official Fermi Science Tools package (http://fermi.gsfc.nasa.gov/ssc/data/analysis/software/). 


## Environment variables

The behavior of gtburst can be customized with the following environment
variables, which must be set before launching gtburst. The first three can
also be changed from the GUI (File -> Configuration...), but those changes
last only for the current session: use the environment variables to change
the defaults for all future sessions.

| Variable | Description | Default |
|---|---|---|
| `GTBURST_DATA` | Directory where downloaded data are stored (one subdirectory per trigger, e.g. `bn261205790`). It is created if it does not exist. | `~/FermiData` |
| `GTBURST_FTP` | Remote data repository used to download GBM and LLE data, and the LAT data files produced by the query to the LAT data server. | `ftps://heasarc.gsfc.nasa.gov/fermi/data` |
| `GTBURST_NCPUS` | Maximum number of CPUs to use in parallel computations (capped to the number of CPUs available). | all the available CPUs |
| `GTBURST_SCALING` | Scaling factor for the size of the text in the GUI (see below). | `1` |

For example:

    export GTBURST_DATA=/data/fermi
    export GTBURST_NCPUS=4
    gtburst

### Text too small on HiDPI screens

If the text in the GUI is too small (for example on HiDPI screens under Wayland,
where the screen resolution is not detected correctly), set `GTBURST_SCALING`
to a scaling factor before launching gtburst, e.g.:

    export GTBURST_SCALING=2
    gtburst

`GTBURST_SCALING=2` doubles the size of all the text. If the variable is not
set, the default size is used.
