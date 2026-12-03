FROM python:3.12-slim AS build

RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY src/ src/
COPY scripts/gen_demo_vcf.py scripts/gen_demo_vcf.py
RUN mkdir -p build data \
    && g++ -O3 -std=c++17 -Wall -Wextra -pthread src/web_query.cpp -o build/query_worker \
    && python3 scripts/gen_demo_vcf.py --rows 50000 --patients 500 --genes 256 --out data/demo.vcf

FROM python:3.12-slim

RUN apt-get update \
    && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
RUN pip install --no-cache-dir 'fastapi>=0.110,<1' 'uvicorn[standard]>=0.29,<1'
COPY --from=build /app/build/query_worker build/query_worker
COPY --from=build /app/data/demo.vcf data/demo.vcf
COPY web/ web/

ENV PORT=10000
ENV WEB_THREADS=2
ENV DESIGN_P=2
EXPOSE 10000
CMD ["sh", "-c", "uvicorn web.app:app --host 0.0.0.0 --port ${PORT:-10000}"]
