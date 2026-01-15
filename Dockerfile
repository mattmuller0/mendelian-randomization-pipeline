FROM rocker/r-ver:4.3.2

LABEL maintainer="MR Pipeline"
LABEL description="Mendelian Randomization analysis pipeline using TwoSampleMR"

# System dependencies for R packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libgit2-dev \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libicu-dev \
    pandoc \
    && rm -rf /var/lib/apt/lists/*

# Set working directory
WORKDIR /mr-pipeline

# Install renv
RUN R -e "install.packages('renv', repos = 'https://cloud.r-project.org')"

# Copy renv files first for caching
COPY renv.lock renv.lock
COPY .Rprofile .Rprofile
COPY renv/activate.R renv/activate.R

# Restore R environment from lockfile
RUN R -e "renv::restore(prompt = FALSE)"

# Copy project files
COPY . .

# Create output directory
RUN mkdir -p /output

# Set entry point
ENTRYPOINT ["Rscript", "R/main.R"]

# Default command shows help
CMD ["--help"]
