\echo 'Q2: Rank wolves by aggregate genetic distance from wolf 1'

\echo 'Execution plan and top 15 wolves'

EXPLAIN (ANALYZE, BUFFERS)
WITH reference_wolf AS (
    SELECT
        g.gt,
        i.grp AS reference_group
    FROM individual_genotype g
    JOIN individual i ON i.id = g.ind_id
    WHERE i.id = 1
),
ranked_wolves AS (
    SELECT
        candidate.id AS wolf_id,
        candidate.grp AS wolf_group,
        reference_wolf.reference_group,
        genetic_distance(reference_wolf.gt, g.gt) AS distance
    FROM individual_genotype g
    JOIN individual candidate
        ON candidate.id = g.ind_id
    CROSS JOIN reference_wolf
    WHERE candidate.species = 1
      AND candidate.id <> 1
      AND region(g.gt)::text = region(reference_wolf.gt)::text
    GROUP BY
        candidate.id,
        candidate.grp,
        reference_wolf.reference_group
)
SELECT
    wolf_id,
    wolf_group,
    ROUND(distance::numeric, 6) AS genetic_distance,
    wolf_group = reference_group AS same_group_as_reference
FROM ranked_wolves
ORDER BY distance, wolf_id
LIMIT 15;

\echo 'Top three wolves and group comparison'

WITH reference_wolf AS (
    SELECT
        g.gt,
        i.grp AS reference_group
    FROM individual_genotype g
    JOIN individual i ON i.id = g.ind_id
    WHERE i.id = 1
),
ranked_wolves AS (
    SELECT
        candidate.id AS wolf_id,
        candidate.grp AS wolf_group,
        reference_wolf.reference_group,
        genetic_distance(reference_wolf.gt, g.gt) AS distance
    FROM individual_genotype g
    JOIN individual candidate
        ON candidate.id = g.ind_id
    CROSS JOIN reference_wolf
    WHERE candidate.species = 1
      AND candidate.id <> 1
      AND region(g.gt)::text = region(reference_wolf.gt)::text
    GROUP BY
        candidate.id,
        candidate.grp,
        reference_wolf.reference_group
)
SELECT
    wolf_id,
    wolf_group,
    ROUND(distance::numeric, 6) AS genetic_distance,
    wolf_group = reference_group AS same_group_as_reference
FROM ranked_wolves
ORDER BY distance, wolf_id
LIMIT 3;
