# PCM container: Python 3 / R 4.4 / Modeller 10 + the legacy structure-quality
# binaries (ProQ 1, LGscore, MaxSub, NACCESS, STRIDE, MAMMOTH, TM-align,
# PSIPRED 4.02 single-sequence, MyPMFs scoring) taken unchanged from the
# published PCM image (Zenodo 7432803) so that scores stay comparable.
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
 && unsquashfs -q -o "${offset}" -d /legacy /pcm.img usr/local/bin usr/lib/x86_64-linux-gnu \
 && rm /pcm.img \
 && cd /legacy/usr/local/bin \
 && mkdir -p /keep \
 && cp -a ProQ ProQ_contacts ar* lgscore maxsub map_db naccess2.1.1 mammoth scoring TMalign \
          psipred psipass2 seq2mtx runpsipred data /keep/ \
 && mkdir -p /keep/stride && cp -a stride/stride /keep/stride/ \
 && mkdir -p /keeplib && cp -a /legacy/usr/lib/x86_64-linux-gnu/libgfortran.so.3* /keeplib/

FROM --platform=linux/amd64 ubuntu:24.04
ARG KEY_MODELLER
ARG MAMBA_VERSION=2.0.5
ENV DEBIAN_FRONTEND=noninteractive \
    LC_ALL=C.UTF-8 \
    MAMBA_ROOT_PREFIX=/opt/conda \
    PATH=/usr/local/bin:/opt/conda/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    PROQ_DIR12=/usr/local/bin/ \
    NACCESS=/usr/local/bin/naccess2.1.1/naccess \
    STRIDE=/usr/local/bin/stride/stride

# 32-bit runtime for lgscore/maxsub/ProQ_contacts, csh for runpsipred/naccess
RUN dpkg --add-architecture i386 \
 && apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl bzip2 tcsh perl \
        libc6:i386 zlib1g:i386 libstdc++6 libquadmath0 \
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
# NACCESS (used by ProQ) was built against gfortran 3
COPY --from=legacy /keeplib/ /usr/local/lib/

RUN ldconfig \
 && cd /usr/local/bin \
 && for b in lgscore maxsub ProQ_contacts map_db scoring psipred psipass2 seq2mtx stride/stride naccess2.1.1/accall; do \
        if ldd "$b" | grep -q "not found"; then echo "missing library for $b" >&2; ldd "$b"; exit 1; fi; \
    done \
 && TMalign 2>&1 | grep -q TM-align \
 && Rscript -e 'library(e1071); library(rmarkdown); library(pROC); library(DT)' \
 && blastp -version && mmseqs version && hmmsearch -h | head -2

LABEL org.opencontainers.image.source="https://github.com/aghozlane/pcm" \
      org.opencontainers.image.description="PCM: Pairwise Comparative Modelling" \
      org.opencontainers.image.licenses="GPL-3.0"
