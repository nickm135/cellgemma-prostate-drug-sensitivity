# Analysis image for the virtual-cell prostate evaluation.
# CPU-only: data wrangling, baselines, cell-eval, regression, figures.
# GPU inference (CellGemma, STATE) uses a separate image built at Gate 1.
#
# Build:  docker build -t vcprostate:gate0 .
# Run:    docker run --rm -v "%cd%:/work" vcprostate:gate0 python scripts/gate0b_lincs_audit.py
#
# Base image is pinned by tag. At Gate 1 replace the tag with an immutable
# digest (python:3.11.x-slim-bookworm@sha256:...) once built on a machine with
# Docker, and commit it.
FROM python:3.11-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

WORKDIR /work

COPY env/requirements.txt /tmp/requirements.txt
RUN pip install -r /tmp/requirements.txt

COPY pyproject.toml ./
COPY src ./src
RUN pip install --no-deps -e .

COPY . .

CMD ["python", "-c", "import sys; print(sys.version)"]
