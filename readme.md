# pystampas

## Getting Started


### Prerequisites

Prerequisites python packages are listed in requirements.txt.

```
python 3.6
requirements.txt
```
To install python packages just run

```
pip3 install -r requirements.txt
```

### Setting a virtual environment

It is easier to run the program from a python virtual environment.
To create a virtual environment :

```
python36 -m venv path/to/venv
```

To enter a virtual environment :
```
source path/to/env/bin/activate
```

Leave a virtual environment :
```
deactivate
```

### Installation

+ **From outside the virtual environment,** copy the git repository :

```
git clone git@git.ligo.org:adrian.macquet/pystampas.git
```

+ If necessary modify the header of bin/stampas to ensure that it corresponds to your python interpreter (if you use a virtual environment, give the path to the python interpreter that is inside this environment).
```
\#!path/to/env/bin/python3.6
```

+ Set environment variables
```
export PYTHONPATH="${PYTHONPATH}:"path/to/pystampas
export STAMPASDIR=path/to/pystampas
export PATH=$PATH:path/to/pystampas/bin
```
(or source the init.sh script from the pystampas directory)

### Create a new project


```
stampas --project path/to/project run start stop calibration
```






