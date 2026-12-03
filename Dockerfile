FROM python:3.12-slim AS build

RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
RUN pip install --no-cache-dir numpy pandas matplotlib
COPY src/ src/
COPY scripts/gen_demo_vcf.py scripts/gen_demo_vcf.py
COPY scripts/analyze.py scripts/analyze.py
RUN mkdir -p build data results \
    && g++ -O3 -std=c++17 -Wall -Wextra -pthread src/web_query.cpp -o build/query_worker \
    && g++ -O3 -std=c++17 -Wall -Wextra -pthread src/bench.cpp -o build/bench \
    && python3 scripts/gen_demo_vcf.py --rows 50000 --patients 500 --genes 256 --out data/demo.vcf \
    && ./build/bench --vcf data/demo.vcf --out results --threads 2 --design-p 2 --k 4 --par-threshold 0 --max-rows 10000 \
    && python3 scripts/analyze.py results

FROM python:3.12-slim

RUN apt-get update \
    && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
RUN pip install --no-cache-dir 'fastapi>=0.110,<1' 'uvicorn[standard]>=0.29,<1'
COPY --from=build /app/build/query_worker build/query_worker
COPY --from=build /app/data/demo.vcf data/demo.vcf
COPY --from=build /app/results/figures/ results/figures/
COPY web/ web/

ENV PORT=10000
ENV WEB_THREADS=2
ENV DESIGN_P=2
EXPOSE 10000
CMD ["sh", "-c", "uvicorn web.app:app --host 0.0.0.0 --port ${PORT:-10000}"]
