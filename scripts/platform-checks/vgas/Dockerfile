# syntax=docker/dockerfile:1
# Vgas (Zhang et al. 2019, Front Microbiol 10:184), for gene_finding_check.cs --orf-finding --vgas. The only build found is the 2020 conda
# package; its licence field says "Other" and the package holds no terms, so the program is fetched at build time and never committed.
# The package's BLAST database of viral proteins is left out: it likely holds the genes the check asks for (Vgas reads it only with -b).
# Build:  docker build -t cat-vgas:each scripts/platform-checks/vgas
# Run:    docker run --rm -i --network none --read-only --tmpfs /tmp cat-vgas:each [vgas options] < records.fa
# (The tag is not cat-vgas:check: on 2026-12-30 another build, a micromamba install of the whole conda package, took that name.)
FROM ubuntu:22.04 AS package
RUN apt-get update && apt-get install -y --no-install-recommends bzip2
ADD --checksum=sha256:65977b69d779eb73bcc2ee4ee454e67ede0c32aac07a95d7171a8b96e8ee2dd3 \
    https://conda.anaconda.org/HCC/linux-64/vgas-0.0.2020.07.22-0.tar.bz2 /vgas.tar.bz2
RUN tar xjf /vgas.tar.bz2 bin/vgas

FROM ubuntu:22.04
COPY --from=package /bin/vgas /usr/local/bin/vgas
# Vgas joins a FASTA's records into one genome, so each record is run alone. Per record: ">number exit-code", then its gene rows, or the
# end of its log after "#" when it failed (it also exits non-zero when it finds no gene).
COPY <<'EOF' /usr/local/bin/vgas-each
#!/bin/bash
mkdir /tmp/w && cd /tmp/w || exit 1
awk '/^>/ { if (f) close(f); f = sprintf("%06d.fa", ++n) } { print > f }'
for f in *.fa; do
  rm -f out.txt
  timeout 30 vgas "$f" out.txt "$@" > log.txt 2>&1 < /dev/null
  code=$?
  echo ">$((10#${f%.fa})) $code"
  if [ $code -eq 0 ]; then grep -E '^ +[0-9]+ +[0-9]+ +[0-9]+ +[+-]' out.txt
  else grep -v '^ *$' log.txt | tail -n 2 | sed 's/^/# /'; fi
done
exit 0
EOF
RUN chmod +x /usr/local/bin/vgas-each
ENTRYPOINT ["/usr/local/bin/vgas-each"]
