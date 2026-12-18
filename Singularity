Bootstrap: docker
From: python:3.13.5-slim

%files
    requirements.txt requirements.txt

%post
    apt-get update &&
apt-get -y install --no-install-recommends gcc g++
    pip install uv
    uv pip install --system -r requirements.txt
