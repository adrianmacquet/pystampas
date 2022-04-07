# PySTAMPAS - Long transient GW pipeline

PySTAMPAS is a Python implementation of the STAMP pipeline intended to perform unmodelled searches for long-duration transient gravitational-wave signals in LIGO and Virgo data, and optimized for all-sky/all-time analyzes.

## Installation

As of now, the pipeline works within the IGWN conda distribution (see documentation here : https://computing.docs.ligo.org/conda/).

To install PySTAMPAS, it is sufficient to clone this git repository in a machine where the IGWN conda distribution is installed:
```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```

## Quick start
To start using PySTAMPAS, source the following script:
```
source init.sh
```

Most features of the pipeline are available through command line with the _stampas_ executable. Type
```
stampas -h
```
to get a list of the different commands available.

To set up a new project directory:
```
stampas --project $name 
```

You will need to modify in params/bkg.yml and params/inj.yml and params/zerolag.yml the analysis information such as start and stop times, run name, interferometer network, etc ...

In addition to the commands accessible with the _stampas_ executable, standalone utilitary scripts are also available in the _scripts/_ subdirectory. Post-processing scripts in _postprocessing_ are automatically copied in the project directory.

## Documentation

* Original STAMP method: 10.1103/PhysRevD.83.083004 <https://arxiv.org/abs/1012.2150>
* Seedless clustering: 10.1103/PhysRevD.88.083010 <https://arxiv.org/abs/1308.5292>
* Hierarchical method: 10.1103/PhysRevLett.115.181102 <https://arxiv.org/abs/1507.00537>
* PySTAMPAS method paper: 10.1103/PhysRevD.104.102005 <https://arxiv.org/abs/2108.10588>
* Chapter 3 of Adrian Macquet's thesis <https://tel.archives-ouvertes.fr/tel-03416102>

## Getting help

* To report a bug or suggest new features, feel free to create an issue in the git repository (https://git.ligo.org/adrian.macquet/pystampas/-/issues).
* Ask questions in the mattermost channel https://chat.ligo.org/ligo/channels/pystampas.
* Send an email to the developpers.
* The *tutorial* directory contains various tutorials and documentation to understand how the pipeline works.















