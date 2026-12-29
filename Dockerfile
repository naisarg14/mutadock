# syntax=docker/dockerfile:1
#
# MUTADOCK image: conda-forge stack (OpenMM, PDBFixer, meeko, RDKit, AutoDock
# Vina bindings) + PyRosetta, pre-wired so `md_mutate` / `md_dock` / `md_quick`
# work out of the box. This is the recommended way to run mutadock — it
# sidesteps building PyRosetta/OpenMM from source and matching system
# toolchains by hand.
#
# Build:
#   docker build -t mutadock .
# Run the bundled demo (-c is required: AutoSite is not installed here, see
# the note near the end of this file):
#   docker run --rm -it mutadock md_quick --pdb-id 4QJR --mutation A:386:ASN:HIS --ligand-code imatinib -c data/config.txt
# Mount your own data and collect outputs on the host:
#   docker run --rm -it -v "$PWD/work:/work" -w /work mutadock md_mutate -i /work/protein.pdb
#
# Run the browser GUI, reachable only from this machine:
#   docker run --rm -it -p 127.0.0.1:8765:8765 -v "$PWD/work:/work" mutadock \
#     md_gui --host 0.0.0.0 --unsafe-host --no-browser \
#            --workdir /work --state-dir /work/.mutadock-gui
# then open the http://127.0.0.1:8765/auth?token=... URL it prints.
# Why those flags: the GUI binds loopback by default, which inside a
# container only the container itself could reach, so it has to bind
# 0.0.0.0 to be published at all. Publishing as 127.0.0.1:8765:8765
# (not 8765:8765) is what keeps it off the network -- Docker then
# accepts connections only from this machine, which is the same
# exposure as running md_gui natively. Keep both port numbers equal:
# the server checks the Host header against its own port, so
# -p 127.0.0.1:9000:8765 would be refused. --state-dir puts the job
# history on the mounted volume so --rm does not discard it.

# Pinned to amd64 on purpose. PyRosetta's newest linux-aarch64 build is from
# 2023 (the pip installer has no ARM Linux wheel at all), so a native ARM
# build cannot get a current PyRosetta. On Apple Silicon this runs under
# Rosetta 2 -- correct, and slower on exactly the CPU-bound work, so prefer
# a native conda env there (see environment.yml) for long runs.
FROM --platform=linux/amd64 condaforge/miniforge3:26.3.2-3

LABEL org.opencontainers.image.title="mutadock" \
      org.opencontainers.image.description="Protein mutation studies (PyRosetta) and multi-receptor/multi-ligand docking (AutoDock Vina)" \
      org.opencontainers.image.source="https://github.com/naisarg14/mutadock" \
      org.opencontainers.image.licenses="GPL-3.0"

WORKDIR /app

# Install the whole stack first, PyRosetta included -- it now comes from the
# RosettaCommons conda channel listed in environment.yml, so it resolves
# with everything else instead of being fetched by a separate installer
# step afterwards. Several GB, and it needs network access. Kept as its own
# layer, ahead of the source copy, so it is only rebuilt when the
# environment spec changes, not on every source edit.
#
# PyRosetta is licensed separately (free for academic use, paid otherwise);
# building this image accepts that licence on your behalf.
# See https://els2.comotion.uw.edu/product/pyrosetta.
COPY environment.yml .
RUN mamba env create -f environment.yml -n mutadock && \
    mamba clean -afy

# Now bring in the rest of the source and install mutadock itself. This is
# the layer that actually changes on every source edit.
COPY . .
RUN mamba run -n mutadock python -m pip install --no-deps .

# Make the mutadock env the default without requiring `conda activate` or
# `mamba run` in every command.
ENV PATH=/opt/conda/envs/mutadock/bin:$PATH
SHELL ["/bin/bash", "-c"]

# The GUI is served from this port. Publishing it is opt-in: EXPOSE alone
# opens nothing, and the GUI is not started unless you ask for md_gui.
EXPOSE 8765

# AutoSite (ADFRsuite), used by `md_quick` for automatic pocket detection
# when no config file is given, has no conda/PyPI package and isn't installed
# here — see README.md. `md_quick`/`md_dock` still work fully with an
# explicit `-c config.txt` / center+box, so every example in this file and in
# the README's Docker section passes one. `data/config.txt` ships in the image
# and holds the box for the bundled 4QJR example.

ENTRYPOINT []
CMD ["bash"]
