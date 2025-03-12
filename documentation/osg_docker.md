## OSG setup

PyStampas jobs (stage1, stage2 and injections) can be run on OSG grid from the ldas-osg, ldas-osg2 and ldas-osg3 at CIT, LLO and LHO. PyStampas environement is transfered into remote working nodes through a container. The container needs to be created first. This tutorial explain how to generate a docker container.
First, one creates a project
```
stampas --new_project $name --osg_deploy
```
In this projects the .sub files contains instructions that are specific to the OSG submission. In particular, it defines where to find the Singularity image that contains the PyStampas package. These specials .sub files are stored in dag-osg of the PyStampas git repository.

Second, let's create a container for PyStampas

## Pystampas container
You may need to install docker on your local machine (not working @CIT). JUst followinstructions at https://get.docker.com/

Write a Dockerfile with all dependencies. An example file is in the PyStampas repository.

Here is an example:

```docker
# Use Conda image from docker hub
FROM continuumio/miniconda3:latest

# Install && update
RUN apt-get update && apt-get install -y pkg-config
RUN apt-get update && apt-get install -y gcc
RUN conda install -n base conda && conda update -n base -c defaults conda
RUN conda install -n base setuptools pip

# Copy the file environment.yml into the container
COPY ../env.yml /opt/conda/environment.yml

# Create conda environment
RUN conda env create -f /opt/conda/environment.yml

# Define the work directory
WORKDIR /app

# Copy pystampas
COPY . /app

# Add environment variables
ENV PYTHONPATH "${PYTHONPATH}:/app"
ENV STAMPASDIR /app
ENV PATH "$PATH:/app/bin"
ENV PATH "/opt/conda/envs/pystampas_conda/bin:$PATH"

# Define the USER
ENV USER=pystampasuser

# Activate pystampas_conda environment
RUN conda init && echo "conda activate pystampas_conda" >> ~/.bashrc
```
You may want to disgard some files to reduce the size of the image. Create a .dockerignore file with
```
.git
waveforms
readme.md
Dockerfile
.dockerignore
```

Once the Dockerfile is ready, one builds the container image by running this command:
```
$ sudo docker build -t <pystampas_image>:<version> .
```
Find the image id:
```
$ sudo docker image list
```
To run in interactive mode the image
```
sudo docker run -it <pystampas_image>:<version>
```
Using the image id, save the image to a tar file:

```
$ sudo docker save image_id -o pystampas-container.tar
```
Transfer pystampas-container.tar to the OSGPool access point (ldas-osg2 @CIT for instance), and use Apptainer to convert it to a SIF image:

```
$ apptainer build pystampas-container.sif docker-archive://pystampas-container.tar
```

You may now use the image in the job, using OSDF (Open Science Data Federation) transfer method. Store the .sif file under the "protected" area on your access point:
```
cp pystampas-container.sif /osdf/igwn/cit/staging/$(USER)/.
```
and then use the OSDF url directly in the +SingularityImage attribute.




## Setup
Before submission of a dag on needs to
```
htgettoken -a vault.ligo.org -i igwn
```
Then define your project based on stage1, stage2 and injection. You may want to edit the .sub file that includes the name of the container and set few options.

## Useful commands to debug
To get the list of OSG sites
```
condor_status -pool condor.igwn.org -af GLIDEIN_Site -wide | sort -u
```


## Documentation

* Docker File reference: https://docs.docker.com/reference/dockerfile/
* OSPool Documentation: Containers - Apptainer/Singularity: https://portal.osg-htc.org/documentation/htc_workloads/using_software/containers-singularity/


