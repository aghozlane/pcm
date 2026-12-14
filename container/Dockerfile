# PCM container: every tool from conda (container/environment.yml):
# Modeller 10, PSIPRED, TM-align, HMMER, MMseqs2, BLAST, Clustal Omega,
# Python 3 and R 4.4.
#
# Build (a Modeller licence key is required,
# https://salilab.org/modeller/registration.html):
#   docker build --platform linux/amd64 --build-arg KEY_MODELLER=XXXX -t pcm:dev container/
# The key given at build time is the default; a KEY_MODELLER variable set at
# run time overrides it.

FROM --platform=linux/amd64 ubuntu:24.04
ARG KEY_MODELLER
ARG MAMBA_VERSION=2.0.5
ENV DEBIAN_FRONTEND=noninteractive \
    LC_ALL=C.UTF-8 \
    MAMBA_ROOT_PREFIX=/opt/conda \
    PATH=/opt/conda/bin:/usr/sbin:/usr/bin:/sbin:/bin

# procps: ps for the Nextflow task metrics (procps-ng is Linux-only on conda)
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl bzip2 procps \
 && rm -rf /var/lib/apt/lists/* \
 && curl -fsSL "https://github.com/mamba-org/micromamba-releases/releases/download/${MAMBA_VERSION}-0/micromamba-linux-64" \
        -o /usr/bin/micromamba \
 && chmod +x /usr/bin/micromamba

COPY environment.yml /tmp/environment.yml
RUN test -n "${KEY_MODELLER}" || (echo "KEY_MODELLER build-arg is required" >&2; exit 1) \
 && KEY_MODELLER="${KEY_MODELLER}" micromamba create -y -p /opt/conda -f /tmp/environment.yml \
 && micromamba clean -a -y \
 && cfg=$(python -c "import importlib.util as u, os; print(os.path.join(os.path.dirname(u.find_spec('modeller').origin), 'config.py'))") \
 && sed -i -E "s/^license = (.*)$/import os\nlicense = os.environ.get('KEY_MODELLER') or \1/" "$cfg" \
 && grep -q "os.environ.get('KEY_MODELLER')" "$cfg" \
 && python -c "import modeller; modeller.Environ(); print('modeller', modeller.__version__)"

# every tool must run
RUN cd /tmp \
 && d=/opt/conda/share/psipred/data \
 && printf '>t\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n' > t.fasta \
 && seq2mtx t.fasta > t.mtx \
 && psipred t.mtx $d/weights.dat $d/weights.dat2 $d/weights.dat3 > t.ss \
 && psipass2 $d/weights_p2.dat 1 1.0 1.0 t.ss2 t.ss > t.horiz \
 && test -s t.horiz && rm -f t.* \
 && TMalign -h 2>&1 | grep -q TM-align \
 && Rscript -e 'library(e1071); library(rmarkdown); library(pROC); library(DT)' \
 && blastp -version && mmseqs version && clustalo --version && hmmsearch -h | sed -n 2p

LABEL org.opencontainers.image.source="https://github.com/aghozlane/pcm" \
      org.opencontainers.image.description="PCM: Pairwise Comparative Modelling" \
      org.opencontainers.image.licenses="GPL-3.0"
