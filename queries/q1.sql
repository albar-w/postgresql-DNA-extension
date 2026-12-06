\set ON_ERROR_STOP on
\echo 'Q1: Find wolves carrying the specified genotype pattern'

CREATE INDEX IF NOT EXISTS individual_genotype_gt_gin
ON individual_genotype
USING GIN (gt);

ANALYZE individual_genotype;

\echo 'Sequential scan plan'

SET enable_indexscan = off;
SET enable_bitmapscan = off;
SET enable_seqscan = on;

EXPLAIN (ANALYZE, BUFFERS)
SELECT COUNT(*)
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND region(g.gt)::text = '2:1-30000'
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype;

\echo 'GIN index plan'

SET enable_indexscan = on;
SET enable_bitmapscan = on;
SET enable_seqscan = off;

EXPLAIN (ANALYZE, BUFFERS)
SELECT COUNT(*)
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND region(g.gt)::text = '2:1-30000'
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype;

\echo 'Matching wolf IDs'

RESET enable_indexscan;
RESET enable_bitmapscan;
RESET enable_seqscan;

SELECT g.ind_id AS matching_wolf
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND region(g.gt)::text = '2:1-30000'
  AND g.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY g.ind_id;
