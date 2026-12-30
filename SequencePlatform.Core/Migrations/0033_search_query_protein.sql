-- 0033_search_query_protein.sql: the query protein of a protein search, held only until that search has run.
--
-- The shifted gene score (results/README.md section 2) lets each of the query's windows slide along the protein, so the worker needs the
-- letters, not just the windows the job stored. The worker is a different process from the API, so they cannot be handed over in memory.
--
-- The author's decision (2026-12-30): the input's lifetime is not the result's. The protein is written when the job is queued, read once by
-- the worker, and deleted in the same transaction that marks the job done or failed; the hits keep their 30 days (D7) without it. A job that
-- is requeued still has it, which is what a restarted worker needs. SearchLog.SweepProteinsAsync clears any left by a worker that stopped
-- between claiming a job and finishing it, in hours rather than D7's 30 days. Only jobs on the residue layer hold one: no other score uses it.
--
-- So the guarantee is "not retained", not "never written": NoDnaTests still finds no trace of a marked protein in any column after a search,
-- which is what it asserts, but a pg_dump taken while a job is pending would capture that one protein.

alter table search_run
  add column query_protein text;

comment on column search_run.query_protein is
  'A protein search''s query letters, held only until the search has run: written at enqueue, deleted when the run is marked done or failed '
  '(SearchLog.CompleteAsync, FailAsync, RequeueStuckAsync) or expired, and by SearchLog.SweepProteinsAsync for abandoned jobs. Set only for '
  'protein searches on the residue layer.';

-- The sweep reads only the few rows that still hold one.
create index search_run_protein on search_run (created_at) where query_protein is not null;
