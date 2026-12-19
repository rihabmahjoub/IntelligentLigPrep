# IntelligentLigPrep web application (Render / any Docker host). Listens on $PORT (default 10000).
FROM python:3.13-slim
RUN useradd -m -u 1000 user
WORKDIR /app
RUN apt-get update && apt-get install -y --no-install-recommends libexpat1 libxrender1 libxext6 libsm6 \
    && rm -rf /var/lib/apt/lists/*
COPY --chown=user requirements.txt .
RUN pip install --no-cache-dir --upgrade pip \
 && pip install --no-cache-dir -r requirements.txt gunicorn
USER user
ENV PATH="/home/user/.local/bin:$PATH" PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 PORT=7860
COPY --chown=user app.py .
COPY --chown=user ligprep/ ligprep/
COPY --chown=user templates/ templates/
COPY --chown=user static/ static/
EXPOSE 10000
# shell form so that $PORT is expanded (Render sets it at run time)
CMD gunicorn --workers 1 --threads 2 --timeout 180 --bind 0.0.0.0:${PORT} --access-logfile - --error-logfile - app:app
