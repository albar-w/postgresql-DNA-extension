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
  AND region(g.gt)::text = '1:1-40000'
  AND g.gt @> '1:1001-1050 0000000000000010000000000000000000000000000000?000'::genotype;

\echo 'GIN index plan'

SET enable_indexscan = on;
SET enable_bitmapscan = on;
SET enable_seqscan = off;

EXPLAIN (ANALYZE, BUFFERS)
SELECT COUNT(*)
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND region(g.gt)::text = '1:1-40000'
  AND g.gt @> '1:1001-1050 0000000000000010000000000000000000000000000000?000'::genotype;

\echo 'Final matching count'

RESET enable_indexscan;
RESET enable_bitmapscan;
RESET enable_seqscan;

SELECT COUNT(*) AS matching_wolves
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
WHERE i.species = 1
  AND region(g.gt)::text = '1:1-40000'
  AND g.gt @> '1:1001-1050 0000000000000010000000000000000000000000000000?000'::genotype;
