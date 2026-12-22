-- Amino-acid 4-mer counts of a predicted gene layer, kept apart from the curated ones by their own status (2026-12-22, after Checks A
-- and B of the predicted-CVTree card; results/README.md section 4). Every reader of the curated CVTree index filters on status = 'done',
-- so a 'predicted' row is invisible to it: the signatures, relatives and trees that rank genomes by protein content keep reading
-- curated proteins, and a predicted vector is served only as the suggested view, always labelled as such.
alter table protein_kmer drop constraint protein_kmer_status_check;
alter table protein_kmer add constraint protein_kmer_status_check
  check (status in ('done', 'predicted', 'mismatch', 'missing', 'no_cds'));

-- The payload goes with a status that has counts, which is now either of the two.
alter table protein_kmer drop constraint protein_kmer_check;
alter table protein_kmer add constraint protein_kmer_check
  check ((status in ('done', 'predicted')) = (payload is not null));
