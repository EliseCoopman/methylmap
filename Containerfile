FROM python:3.14-slim AS builder

COPY --from=ghcr.io/astral-sh/uv:0.12.12 /uv /bin/uv

# build against the base image's interpreter
# so the venv it links to is the one the runtime stage has
ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON=/usr/local/bin/python3 \
    UV_PYTHON_DOWNLOADS=never

WORKDIR /app

COPY pyproject.toml uv.lock ./
# the web app runs from the source tree, so only its dependencies are installed
RUN uv sync --frozen --no-dev --extra app --no-install-project


FROM python:3.14-slim
LABEL org.opencontainers.image.source="https://github.com/EliseCoopman/methylmap"

# the base image lags behind Debian's security updates
RUN apt-get update \
 && apt-get upgrade -y \
 && rm -rf /var/lib/apt/lists/*

# nothing installs packages at runtime so remove it
RUN rm -rf /usr/local/lib/python3.*/site-packages/pip* /usr/local/bin/pip*

ENV PYTHONUNBUFFERED=1 \
    PATH=/app/.venv/bin:$PATH

WORKDIR /app

# same path as the builder, so the venv's shebangs still resolve
COPY --from=builder /app/.venv /app/.venv
COPY app.py .
COPY methylmap/ ./methylmap/
COPY assets/ ./assets/

RUN useradd --create-home --uid 10001 app
USER app

EXPOSE 8080

# The data is mounted at /data (see create_wsgi_app in app.py):
#   /data/1000Genomes_all.tsv.gz(.tbi)   (METHYLMAP_DB)
#   /data/annotation/*_sorted.gff3.gz(.tbi)   (METHYLMAP_ANNOTATIONDIR)
#   the gene annotation for gene names (METHYLMAP_GFF)
# threads: requests reading a large region can take a while; with sync workers a request
# longer than the 30 s worker timeout is killed
CMD ["gunicorn", "--bind", "0.0.0.0:8080", "--workers", "2", "--threads", "4", "--preload", "--access-logfile", "-", "app:create_wsgi_app()"]
