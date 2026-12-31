# GeneMark-ES's Perl runtime and nothing else. The tool and its licence key are the user's own download (GeneMark's licence forbids
# redistributing them), so neither is baked in: they are mounted at run time from the git-ignored data/genomes/eukaryotes/genemark/.
# Build:  docker build -t genemark-es-deps scripts/platform-checks/genemark
# Run:    see README.md in this folder.
FROM ubuntu:22.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends perl build-essential cpanminus ca-certificates \
 && cpanm --notest YAML Hash::Merge Logger::Simple Parallel::ForkManager MCE::Mutex Math::Utils \
 && rm -rf /var/lib/apt/lists/* /root/.cpanm
# Fails the build, not the first run, if a module GeneMark-ES loads is missing.
RUN perl -MYAML -MHash::Merge -MLogger::Simple -MParallel::ForkManager -MMCE::Mutex -Mthreads -Mthreads::shared -MThread::Queue -e 'print "perl modules ok\n"'
WORKDIR /work
