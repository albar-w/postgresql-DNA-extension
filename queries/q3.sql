\echo 'Q3: Compare serial and parallel reference construction'

\echo 'Serial execution plan'

SET max_parallel_workers_per_gather = 0;

EXPLAIN (ANALYZE, BUFFERS)
SELECT
    i.species,
    region(d.seq)::text AS chromosome_region,
    reference(d.seq) AS consensus
FROM individual_seq d
JOIN individual i
    ON i.id = d.ind_id
GROUP BY
    i.species,
    region(d.seq)::text
ORDER BY
    i.species,
    region(d.seq)::text;

\echo 'Parallel execution plan'

SET max_parallel_workers_per_gather = 4;
SET min_parallel_table_scan_size = 0;
SET parallel_setup_cost = 0;
SET parallel_tuple_cost = 0;

EXPLAIN (ANALYZE, BUFFERS)
SELECT
    i.species,
    region(d.seq)::text AS chromosome_region,
    reference(d.seq) AS consensus
FROM individual_seq d
JOIN individual i
    ON i.id = d.ind_id
GROUP BY
    i.species,
    region(d.seq)::text
ORDER BY
    i.species,
    region(d.seq)::text;

\echo 'Compare serial and parallel results'

WITH serial_result AS (
    SELECT
        i.species,
        region(d.seq)::text AS chromosome_region,
        reference(d.seq)::text AS consensus
    FROM individual_seq d
    JOIN individual i ON i.id = d.ind_id
    GROUP BY i.species, region(d.seq)::text
),
parallel_result AS (
    SELECT
        i.species,
        region(d.seq)::text AS chromosome_region,
        reference(d.seq)::text AS consensus
    FROM individual_seq d
    JOIN individual i ON i.id = d.ind_id
    GROUP BY i.species, region(d.seq)::text
)
SELECT
    COUNT(*) AS compared_references,
    COUNT(*) FILTER (
        WHERE serial_result.consensus IS DISTINCT FROM parallel_result.consensus
    ) AS mismatched_references
FROM serial_result
FULL JOIN parallel_result
    USING (species, chromosome_region);

RESET max_parallel_workers_per_gather;
RESET min_parallel_table_scan_size;
RESET parallel_setup_cost;
RESET parallel_tuple_cost;
