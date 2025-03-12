# Use Conda image from docker hub
FROM continuumio/miniconda3:latest

# Install && update
RUN apt-get update && apt-get install -y pkg-config
RUN apt-get update && apt-get install -y gcc
RUN conda install -n base conda && conda update -n base -c defaults conda
RUN conda install -n base setuptools pip

# Copy the file environment.yml into the container
COPY ./env.yml /opt/conda/environment.yml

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
