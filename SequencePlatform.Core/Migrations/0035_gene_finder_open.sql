-- 0035_gene_finder_open.sql: any tool can read a predicted layer (2026-12-31, the gene finder layer; the author's wish to change a tool or add one
-- without touching the schema). Migration 0034 listed the two tools there were. A tool added now is a class and a rule in Core (GeneFinders), so
-- the name is checked for its shape, which GeneFinders checks the same way, and no longer for membership. The version a tool read the layer with
-- (a program's, or the date a rule last changed) is kept beside the name; layers written before this have none, which is "not recorded".
alter table gene_name drop constraint gene_name_finder_check;
alter table gene_name add constraint gene_name_finder_check check (finder ~ '^[a-z0-9][a-z0-9._-]{0,39}$');
alter table gene_name add column finder_version text;
alter table gene_name add constraint gene_name_finder_version_check
  check (finder_version is null or (finder is not null and finder_version ~ '^[A-Za-z0-9][A-Za-z0-9._+-]{0,39}$'));
