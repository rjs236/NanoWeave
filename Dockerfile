# Production container for NanoWeave (includes RDKit, OpenMM, Open Babel, Biopython, and AutoDock Vina)
FROM python:3.12-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    OPENMM_DEFAULT_PLATFORM=CPU

# System dependencies for RDKit/OpenBabel/OpenMM + AutoDock Vina CLI
RUN apt-get update && apt-get install -y --no-install-recommends \
    autodock-vina \
    libxrender1 \
    libxext6 \
    libexpat1 \
    libgomp1 \
    libgl1 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY requirements.txt .
RUN pip install --upgrade pip && \
    pip install -r requirements.txt && \
    pip install gunicorn>=22.0.0

COPY . .

RUN mkdir -p /app/instance /app/uploads /app/results /app/reports

EXPOSE 5000

# Use 1 worker with threads so SQLite + in-process TaskManager ThreadPoolExecutor share state cleanly
CMD ["sh", "-c", "gunicorn --bind 0.0.0.0:${PORT:-5000} --workers 1 --threads 4 --timeout 300 'app:create_app()'"]
