-- 0029_upload_gene_layer.sql: a gene layer for uploads (C4b, 2026-12-10, the author's decision: an upload may carry its annotation as a
-- GenBank file, its genes profiled on the server). The API (sequence_app) now writes the gene tables, but only for uploads: row-level
-- security lets it insert, change or delete a record's gene rows, names and amino-acid k-mers only when the record's source has an
-- owner, so a flaw in the API can't touch a catalogue record's gene layer. Reads stay open (using true): protein search already keeps
-- only the rows its viewer may see (Catalogue visibility), and every other reader checks the record first.
--
-- gene_name_text is a shared list of distinct names, so an upload's protein names join it; it is only ever read through a record's
-- gene_name row, which visibility guards. Writes from the Ingest (the table owner) are unaffected: policies bind sequence_app only.

alter table gene_name drop constraint gene_name_source_check;
alter table gene_name add constraint gene_name_source_check check (source in ('bvbrc', 'ncbi', 'upload'));

create function sequence_is_upload(sequence_id bigint) returns boolean
  language sql stable
  as $$ select exists (select 1 from sequence_record r join sequence_source s on s.id = r.source_id
                       where r.id = sequence_id and s.owner_id is not null) $$;

grant insert, delete on gene_profile_codon to sequence_app;
grant insert, update on protein_kmer to sequence_app;
grant insert, update on gene_name to sequence_app;
grant insert on gene_name_text to sequence_app;

alter table gene_profile_codon enable row level security;
create policy gene_profile_codon_read on gene_profile_codon for select to sequence_app using (true);
create policy gene_profile_codon_insert on gene_profile_codon for insert to sequence_app with check (sequence_is_upload(sequence_id));
create policy gene_profile_codon_delete on gene_profile_codon for delete to sequence_app using (sequence_is_upload(sequence_id));

alter table protein_kmer enable row level security;
create policy protein_kmer_read on protein_kmer for select to sequence_app using (true);
create policy protein_kmer_insert on protein_kmer for insert to sequence_app with check (sequence_is_upload(sequence_id));
create policy protein_kmer_update on protein_kmer for update to sequence_app
  using (sequence_is_upload(sequence_id)) with check (sequence_is_upload(sequence_id));

alter table gene_name enable row level security;
create policy gene_name_read on gene_name for select to sequence_app using (true);
create policy gene_name_insert on gene_name for insert to sequence_app with check (sequence_is_upload(sequence_id));
create policy gene_name_update on gene_name for update to sequence_app
  using (sequence_is_upload(sequence_id)) with check (sequence_is_upload(sequence_id));
