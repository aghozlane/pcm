# PCM container: Python 3 / R 4.4 / Modeller 10, plus TM-align and
# PSIPRED 4.02 single-sequence taken unchanged from the published PCM image
# (Zenodo 7432803) so that the TM-align scores and the PSIPRED restraints
# used for modelling stay comparable with the learning set.
#
# Build (Modeller licence key is required, https://salilab.org/modeller/registration.html):
#   docker build --platform linux/amd64 --build-arg KEY_MODELLER=XXXX -t pcm:dev container/

FROM --platform=linux/amd64 alpine:3.20 AS legacy
ARG LEGACY_SIF_URL="https://zenodo.org/records/7432803/files/pcm_202010.img?download=1"
ARG LEGACY_SIF_MD5=""
RUN apk add --no-cache curl grep squashfs-tools
RUN curl -fsSL -o /pcm.img "${LEGACY_SIF_URL}" \
 && if [ -n "${LEGACY_SIF_MD5}" ]; then echo "${LEGACY_SIF_MD5}  /pcm.img" | md5sum -c -; fi \
 && offset=$(LC_ALL=C grep -obUa hsqs /pcm.img | head -1 | cut -d: -f1) \
 && unsquashfs -q -o "${offset}" -d /legacy /pcm.img usr/local/bin \
 && rm /pcm.img \
 && cd /legacy/usr/local/bin \
 && mkdir -p /keep \
 && cp -a TMalign psipred psipass2 seq2mtx runpsipred data /keep/

FROM --platform=linux/amd64 ubuntu:24.04
ARG KEY_MODELLER
ARG MAMBA_VERSION=2.0.5
ENV DEBIAN_FRONTEND=noninteractive \
    LC_ALL=C.UTF-8 \
    MAMBA_ROOT_PREFIX=/opt/conda \
    PATH=/usr/local/bin:/opt/conda/bin:/usr/sbin:/usr/bin:/sbin:/bin

# csh for runpsipred
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl bzip2 tcsh libstdc++6 \
 && rm -rf /var/lib/apt/lists/* \
 && curl -fsSL "https://github.com/mamba-org/micromamba-releases/releases/download/${MAMBA_VERSION}-0/micromamba-linux-64" \
        -o /usr/bin/micromamba \
 && chmod +x /usr/bin/micromamba

COPY environment.yml /tmp/environment.yml
RUN test -n "${KEY_MODELLER}" || (echo "KEY_MODELLER build-arg is required" >&2; exit 1) \
 && KEY_MODELLER="${KEY_MODELLER}" micromamba create -y -p /opt/conda -f /tmp/environment.yml \
 && micromamba clean -a -y \
 && python -c "import modeller; print('modeller', modeller.__version__)"

COPY --from=legacy /keep/ /usr/local/bin/

# The legacy tools must actually run: ldd does not report what is missing
# for a binary of a foreign architecture, so run them.
RUN cd /tmp \
 && TMalign 2>&1 | grep -q TM-align \
 && printf '>t\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n' > t.fasta \
 && runpsipred t.fasta 1 >/dev/null \
 && test -s t.horiz \
 && rm -f t.* \
 && Rscript -e 'library(e1071); library(rmarkdown); library(pROC); library(DT)' \
 && blastp -version && mmseqs version && clustalo --version && hmmsearch -h | sed -n 2p

LABEL org.opencontainers.image.source="https://github.com/aghozlane/pcm" \
      org.opencontainers.image.description="PCM: Pairwise Comparative Modelling" \
      org.opencontainers.image.licenses="GPL-3.0"
