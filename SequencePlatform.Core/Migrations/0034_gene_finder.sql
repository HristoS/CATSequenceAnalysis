-- 0034_gene_finder.sql: which tool read a predicted gene layer (2026-12-30, the author's decision to take genes from proven free tools).
-- Until now every predicted layer came from one rule (GenePrediction, eukaryote-infecting RNA viruses). Prodigal now reads the other
-- viruses, bacteria, archaea and plasmids nobody annotated (GeneFinder in Core), so a layer says which of the two made it: a reader judges
-- them by different numbers, and a change of our rule rewrites only its own layers.
alter table gene_name add column finder text check (finder in ('orf-rule', 'prodigal'));
update gene_name set finder = 'orf-rule' where source = 'predicted';
alter table gene_name add constraint gene_name_finder_source_check check (finder is null or source = 'predicted');

-- A record its provider annotates no genes on ('no_cds') and whose finder found none either: 'no_prediction', so the pass that predicts
-- genes counts it as done instead of downloading it again every time.
alter table protein_kmer drop constraint protein_kmer_status_check;
alter table protein_kmer add constraint protein_kmer_status_check
  check (status in ('done', 'predicted', 'mismatch', 'missing', 'no_cds', 'no_prediction'));
