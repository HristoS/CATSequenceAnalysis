-- 0036_gene_relatives_pass.sql: genes for eukaryote genomes nobody annotated, placed from the proteins of their closest annotated relatives
-- (2026-12-31, the author's idea of "connecting the dots", the relatives card's steps 2 to 4; results/README.md section 2). The layer itself is
-- written as any predicted layer is (0031, 0034, 0035): gene_name.source = 'predicted' and finder = 'miniprot-relatives', its genes in the codon
-- and residue rows, no family and no name per gene. What this table adds is what the pass found for each genome it judged, so that a rerun skips
-- it and a reader can say which genomes the genes came from.
--
-- done: a layer was written; relatives holds the accessions of the annotated genomes whose proteins were placed. poor_relative: too few of the
-- relatives' proteins landed on the genome (under 0.7 kept placements per protein, the gate set from the check), so nothing was written.
-- no_relative: no annotated genome of the same genus, or none the pass could read. too_large: the genome is over the size the job's memory takes
-- (a bigger machine retries it with --retry). mismatch: the genome NCBI serves is no longer the one the record was made from (length or
-- dinucleotide counts differ). unsupported: a genetic code the gene layer doesn't read. failed: miniprot failed or ran out of time (--retry).
-- A download error writes nothing, so the next run tries the genome again.
--
-- Amino-acid 4-mers are not stored for these layers, and protein_kmer keeps its no_cds row: no reader of the CVTree index takes a eukaryote's
-- vectors (SignatureIndex.HasCvTree), a layer made of a relative's genes would look like that relative if one did, and backfill-genes-ncbi
-- --recheck still finds the genome if NCBI annotates it later.
create table gene_relatives_pass (
  sequence_id         bigint primary key references sequence_record(id) on delete cascade,
  status              text not null check (status in ('done', 'poor_relative', 'no_relative', 'too_large', 'mismatch', 'unsupported', 'failed')),
  relatives           text[] not null default '{}',
  proteins            integer check (proteins >= 0),
  placed              integer check (placed >= 0),
  genes               integer check (genes >= 0),
  placed_per_protein  real check (placed_per_protein >= 0),
  finder_version      text check (finder_version is null or finder_version ~ '^[A-Za-z0-9][A-Za-z0-9._+-]{0,39}$'),
  detail              text,
  checked_at          timestamptz not null default now(),
  check (status <> 'done' or (genes > 0 and cardinality(relatives) > 0))
);
