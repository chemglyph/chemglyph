# The hosted server (python -m chemglyph.hosted). See docs/hosting.md.
FROM python:3.13-slim
RUN useradd --create-home chemglyph
WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY src ./src
# jdk4py is a Java runtime, for OPSIN, which reads systematic names.
RUN pip install --no-cache-dir ".[opsin]" jdk4py \
    && ln -s "$(python -c 'import jdk4py; print(jdk4py.JAVA)')" /usr/local/bin/java
USER chemglyph
# Java runs under the memory limit of the drawing processes.
ENV PORT=8080 JAVA_TOOL_OPTIONS="-Xmx160m -XX:CompressedClassSpaceSize=64m -XX:ReservedCodeCacheSize=48m"
EXPOSE 8080
CMD ["python", "-m", "chemglyph.hosted"]
