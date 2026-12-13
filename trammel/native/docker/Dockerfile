# The Trammel engine lab: arm64 Debian trixie with Python 3.13 (as on the tablet), gcc 14, qemu-user (to run as a Cortex-A53),
# Eigen (SolveSpace's solver), OpenCascade (to check every STEP and STL), ezdxf (DXF), numpy and Pillow (renders), and the
# libraries solvespace-cli needs (cairo, png, freetype) to load .slvs files.
FROM --platform=linux/arm64 python:3.13-slim-trixie
RUN apt-get -qq update && apt-get -qq install -y --no-install-recommends build-essential qemu-user libgl1 libx11-6 libxrender1 libxext6 binutils >/dev/null && rm -rf /var/lib/apt/lists/*
RUN PIP_ROOT_USER_ACTION=ignore pip -q install cadquery-ocp-novtk ezdxf
RUN apt-get -qq update && apt-get -qq install -y --no-install-recommends libeigen3-dev libcairo2 libpng16-16t64 libfreetype6 libfontconfig1 libjson-c5 zlib1g >/dev/null && rm -rf /var/lib/apt/lists/*
RUN PIP_ROOT_USER_ACTION=ignore pip -q install numpy pillow pytest
