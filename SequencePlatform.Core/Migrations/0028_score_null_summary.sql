-- 0028_score_null_summary.sql: each score_null cell's summary, stored when the cell is built (2026-12-04), for the page that shows the
-- null (GET /api/null). Read from the arrays on request, the summary took 0.8 s warm and 3.3 s cold over 1,579 cells (each array is
-- unpacked whole), above the 1 s the page allows, so build-null writes it beside the scores (ScoreNullStore.SaveAsync). Existing rows
-- are filled here from their arrays, once. Scores are sorted ascending; a quantile q is scores[max(1, ceil(q * n))].
--   tenth_highest: the score above which fewer than 10 null scores lie, where a p from this cell becomes only an upper bound
--   (ScoreNullCell.PValue's 10 exceedances).
alter table score_null
  add column sample_count  integer,
  add column median        real,
  add column p90           real,
  add column p99           real,
  add column p999          real,
  add column tenth_highest real,
  add column max_score     real;

update score_null set
  sample_count  = cardinality(scores),
  median        = scores[greatest(1, ceil(0.5 * cardinality(scores))::int)],
  p90           = scores[greatest(1, ceil(0.9 * cardinality(scores))::int)],
  p99           = scores[greatest(1, ceil(0.99 * cardinality(scores))::int)],
  p999          = scores[greatest(1, ceil(0.999 * cardinality(scores))::int)],
  tenth_highest = scores[greatest(1, cardinality(scores) - 9)],
  max_score     = scores[cardinality(scores)];

alter table score_null
  alter column sample_count set not null,
  alter column median set not null,
  alter column p90 set not null,
  alter column p99 set not null,
  alter column p999 set not null,
  alter column tenth_highest set not null,
  alter column max_score set not null;
