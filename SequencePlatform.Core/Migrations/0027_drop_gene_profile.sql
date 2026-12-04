-- 0027_drop_gene_profile.sql: platform W3b phase 6f (2026-12-03, the author's decision). The codon gene profile (gene_profile_codon, 0026)
-- is the only gene layer: every reader moved to it in phase 6 (the classic 9 numbers per window are rebuilt exactly from its 27), so the
-- classic rows (gene_profile, 0017), the codon pass's bookkeeping and the classic layer's score null go. search_run.gene_layer stays: a
-- job queued before this keeps 'classic' and its 9 numbers per window, readable but not runnable.
--
-- Guard: a record with classic rows and no codon rows would lose its gene layer, so the migration refuses to run while one exists. On a
-- catalogue that predates 0026 (the server until its codon backfill), deploy the W3b phase 6a-6e build first and run
-- `backfill-genes --codon` and `backfill-genes-ncbi --codon` there; a record the codon pass can't rebuild is rerun through its gene pass,
-- or its classic rows deleted, before this migration can apply.
do $$
declare
  uncovered bigint;
begin
  select count(distinct g.sequence_id) into uncovered from gene_profile g
  where not exists (select 1 from gene_profile_codon c where c.sequence_id = g.sequence_id);
  if uncovered > 0 then
    raise exception '0027: % record(s) have classic gene rows and no codon rows; run the codon pass (W3b phase 6a-6e build) first', uncovered;
  end if;
end $$;

drop table gene_profile;
drop table gene_codon_pass;

-- Method versions 1 and 2 were the classic score's nulls; 3 is the codon layer's.
delete from protein_score_null where method_version <> '3';
