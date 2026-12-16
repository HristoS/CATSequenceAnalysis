-- 0030_gene_profile_residue.sql: L41 build phase 3 (2026-12-16, the author's go). The residue gene profile (ZCurveResidueProfile: the
-- codon profile's 27 numbers plus 14 of the encoded protein, 4-bit levels, 21 bytes a window, ZCGP versions 6 and 7) beside the codon
-- one (gene_profile_codon, 0026), which keeps serving every reader until the switch (results/README.md section 2: +7.5 points of
-- homolog top-1 across genera on an unseen corpus). Same genes, same buckets, same rules as 0026: bucket 0 for genes of 500 aa and
-- more, 1-25 by length below, and every record the pass finishes has a bucket 0 row.
create table gene_profile_residue (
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

create index gene_profile_residue_bucket on gene_profile_residue (bucket);

-- What the residue pass (records stored before this migration, downloaded again) found for each record it judged, so a rerun skips it.
-- genes_differ: the provider's coding sequences no longer give the stored codon gene list, so nothing was written (gene indices must
-- agree across the layers: names, matching and hits count on them). cds_changed: an NCBI CDS file whose SHA-256 differs from the one the
-- gene layer recorded.
create table gene_residue_pass (
  sequence_id bigint primary key references sequence_record(id) on delete cascade,
  status      text not null check (status in ('done', 'mismatch', 'missing', 'genes_differ', 'cds_changed', 'failed')),
  detail      text,
  checked_at  timestamptz not null default now()
);

-- A protein job's query built for the residue layer keeps 41 numbers per window in its query_profile.
alter table search_run drop constraint search_run_gene_layer_check;
alter table search_run add constraint search_run_gene_layer_check check (gene_layer in ('classic', 'codon', 'residue'));

-- Uploads write their residue rows as they write their codon rows (0029): the API (sequence_app) only for records whose source has an
-- owner. Reads stay open; protein search keeps only the rows its viewer may see.
grant insert, delete on gene_profile_residue to sequence_app;
alter table gene_profile_residue enable row level security;
create policy gene_profile_residue_read on gene_profile_residue for select to sequence_app using (true);
create policy gene_profile_residue_insert on gene_profile_residue for insert to sequence_app with check (sequence_is_upload(sequence_id));
create policy gene_profile_residue_delete on gene_profile_residue for delete to sequence_app using (sequence_is_upload(sequence_id));
