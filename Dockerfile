# The hosted server (python -m chemglyph.hosted). See docs/hosting.md.
FROM python:3.13-slim
RUN useradd --create-home chemglyph
WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
RUN pip install --no-cache-dir .
USER chemglyph
ENV PORT=8080 CHEMGLYPH_ONLINE=1
EXPOSE 8080
CMD ["python", "-m", "chemglyph.hosted"]
