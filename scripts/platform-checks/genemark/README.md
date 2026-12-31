# GeneMark-ES in Docker

Benchmark card (Open work, Genes in `docs/platform/README.md`): GeneMark-ES, the like-for-like annotation-free self-trainer, on *P. oryzae* and
*A. fumigatus*, judged by `scripts/platform-checks/augustus_check.cs`'s rule. Nothing here runs on the host except Docker.

What is in the repository: this folder, a Perl runtime image (`Dockerfile`). What is not, on purpose: the GeneMark-ES tarball and its licence
key. Both are the user's own download, and the licence forbids redistribution, so they live in the git-ignored
`data/genomes/eukaryotes/genemark/` and are mounted, never baked into an image or committed.

## One-time, by the user

1. Register for the free academic licence at the GeneMark site and download `gmes_linux_64_4.tar.gz` and the 64-bit key `gm_key_64.gz`.
2. Put both in `data/genomes/eukaryotes/genemark/`, then:

```powershell
docker run --rm -v "${PWD}\data\genomes\eukaryotes\genemark:/gm" genemark-es-deps sh -c "cd /gm && tar xzf gmes_linux_64_4.tar.gz && gunzip -c gm_key_64.gz > .gm_key && ls"
```

The key checks the system date and expires after about a year.

## Build the runtime image

```powershell
docker build -t genemark-es-deps scripts/platform-checks/genemark
```

## Run (one genome, fungal mode)

```powershell
$gm = "${PWD}\data\genomes\eukaryotes\genemark"      # holds gmes_linux_64_4/ and .gm_key
$work = "C:\path\outside\the\repo\gm_oryzae"          # holds genome.fa; the output lands in out/
docker run --rm -v "${gm}\gmes_linux_64_4:/opt/gmes" -v "${gm}\.gm_key:/root/.gm_key" -v "${work}:/work" genemark-es-deps `
  sh -c "cd /opt/gmes && perl change_path_in_perl_scripts.pl /usr/bin/perl && cd /work && perl /opt/gmes/gmes_petap.pl --ES --fungus --cores 8 --sequence /work/genome.fa --work_dir /work/out"
```

`--fungus` is what switches on the branch-point and spacer model; without it the standard eukaryotic intron model is used. The tarball directory is
mounted read-write because `change_path_in_perl_scripts.pl` edits its scripts once. Output: `out/genemark.gtf`, and the trained model
`out/data/…/gmhmm.mod`, which holds the branch-point PWM and spacer distribution it learned.

Verify the flags against `perl gmes_petap.pl` with no arguments before the first long run: they are from memory and from a second-hand note.
