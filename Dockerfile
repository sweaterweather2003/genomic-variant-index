FROM eclipse-temurin:21-jdk-jammy AS build

ENV DEBIAN_FRONTEND=noninteractive
WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends \
    bcftools \
    build-essential \
    ca-certificates \
    curl \
    python3 \
    python3-pip \
    python3-venv \
    tabix \
    unzip \
    && rm -rf /var/lib/apt/lists/*

RUN python3 -m venv /opt/venv
ENV PATH="/opt/venv/bin:${PATH}"
RUN pip install --no-cache-dir numpy pandas matplotlib

COPY scripts/ scripts/
COPY src/ src/
COPY web/ web/

RUN mkdir -p data/raw data/real data results build /opt/snpEff \
    && curl -fsSL --retry 3 \
       'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.filtered.shapeit2-duohmm-phased.vcf.gz' \
       -o /tmp/chr22.vcf.gz \
    && curl -fsSL --retry 3 \
       'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_20261129.vcf.gz' \
       -o /tmp/clinvar.vcf.gz \
    && curl -fsSL --retry 3 \
       'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_20261129.vcf.gz.tbi' \
       -o /tmp/clinvar.vcf.gz.tbi \
    && curl -fsSL --retry 3 \
       'https://snpeff-public.s3.amazonaws.com/versions/snpEff_v5_4c_core.zip' \
       -o /tmp/snpEff.zip \
    && unzip -q /tmp/snpEff.zip -d /opt \
    && test -f /opt/snpEff/snpEff.jar \
    && sed -i 's|^data.dir = .*|data.dir = /opt/snpEff/data/|' /opt/snpEff/snpEff.config \
    && grep -q '^data.dir = /opt/snpEff/data/$' /opt/snpEff/snpEff.config \
    && java -jar /opt/snpEff/snpEff.jar download -c /opt/snpEff/snpEff.config GRCh38.p14 \
    && printf '22\tchr22\n' > /tmp/clinvar-chrom-map.txt \
    && CLINVAR_VCF=/tmp/clinvar.vcf.gz \
       CLINVAR_CHROM_MAP=/tmp/clinvar-chrom-map.txt \
       CLINVAR_RELEASE=20261129 \
       SNPEFF_DB=GRCh38.p14 \
       SNPEFF_JAR=/opt/snpEff/snpEff.jar \
       SNPEFF_CONFIG=/opt/snpEff/snpEff.config \
       SAMPLE_COUNT=500 \
       SAMPLE_SEED=42 \
       bash scripts/prepare_real_data.sh /tmp/chr22.vcf.gz data/real \
    && python scripts/sample_flat_vcf.py data/real/real_flat.vcf data/demo.vcf \
       --max-rows 50000 --seed 42 --summary data/demo_metadata.txt \
    && grep -qx 'sampled_patients=500' data/demo_metadata.txt \
    && grep -qx 'sampled_rows=50000' data/demo_metadata.txt \
    && g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -pthread src/web_query.cpp \
       -o build/query_worker \
    && g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -pthread src/bench.cpp \
       -o build/bench \
    && ./build/bench --vcf data/demo.vcf --out results \
       --max-rows 10000 --threads 2 --design-p 2 --k 4 --par-threshold 0 \
    && python scripts/analyze.py results \
    && rm -rf /tmp/chr22.vcf.gz /tmp/clinvar.vcf.gz /tmp/clinvar.vcf.gz.tbi \
       /tmp/snpEff.zip /opt/snpEff/data

FROM python:3.12-slim AS runtime

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    VCF_PATH=/app/data/demo.vcf \
    QUERY_WORKER=/app/build/query_worker \
    PORT=10000
WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends libstdc++6 \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir 'fastapi>=0.110,<1' 'uvicorn[standard]>=0.29,<1'

COPY web/ web/
COPY --from=build /app/build/query_worker build/query_worker
COPY --from=build /app/data/demo.vcf data/demo.vcf
COPY --from=build /app/data/demo_metadata.txt data/demo_metadata.txt
COPY --from=build /app/data/real/metadata.txt data/real_metadata.txt
COPY --from=build /app/data/real/selected_samples.txt data/selected_samples.txt
COPY --from=build /app/results/ results/

EXPOSE 10000
CMD ["sh", "-c", "uvicorn web.app:app --host 0.0.0.0 --port ${PORT:-10000}"]
