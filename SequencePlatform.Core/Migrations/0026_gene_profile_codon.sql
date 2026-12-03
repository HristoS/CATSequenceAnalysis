-- 0026_gene_profile_codon.sql: platform W3b phase 3 (2026-11-25). The codon gene profile (ZCurveCodonProfile: 27 int8 numbers per window,
-- codon positions 1 and 2 apart plus their pair products, ZCGP versions 4 and 5) beside the classic one (gene_profile, 0017), which
-- serves every reader until the switch; by the author's decision (2026-11-25) the codon profile then becomes the only gene profile and a
-- later migration drops gene_profile. Same genes, same buckets, same rules as 0017: bucket 0 for genes of 500 aa and more, 1-25 by
-- length below, and every record the codon pass finishes has a bucket 0 row.
create table gene_profile_codon (
  sequence_id    bigint not null references sequence_record(id) on delete cascade,
  bucket         smallint not null check (bucket between 0 and 25),
  format_version smallint not null,
  gene_count     integer not null check (gene_count >= 0),
  window_count   integer not null check (window_count >= 0),
  payload        bytea not null,
  byte_size      integer not null,
  sha256         bytea not null,
  primary key (sequence_id, bucket)
);

create index gene_profile_codon_bucket on gene_profile_codon (bucket);

-- What the codon pass found for each record it judged, so a rerun skips it (--retry takes the ones not done again). genes_differ: the
-- provider's coding sequences no longer give the stored classic gene list, so nothing was written (gene indices must agree across both
-- layers: gene names, matching and hits count on them). cds_changed: an NCBI CDS file whose SHA-256 differs from the one the classic
-- pass recorded.
create table gene_codon_pass (
  sequence_id bigint primary key references sequence_record(id) on delete cascade,
  status      text not null check (status in ('done', 'mismatch', 'missing', 'genes_differ', 'cds_changed', 'failed')),
  detail      text,
  checked_at  timestamptz not null default now()
);

-- The gene layer a protein job's query was built for: its query_profile holds 9 numbers per window for classic, 27 for codon. Null is
-- classic, which every job before 0026 was. Both tables above are written only by the Ingest; sequence_app reads them by 0021's default
-- privileges and writes this column by its existing grant on search_run.
alter table search_run
  add column gene_layer text check (gene_layer in ('classic', 'codon'));
