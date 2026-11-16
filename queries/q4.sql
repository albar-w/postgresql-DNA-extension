\echo 'Q4: Individuals with the highest proportion of unknown genotype positions'

\echo 'Execution plan'

EXPLAIN (ANALYZE, BUFFERS)
WITH individual_missingness AS (
    SELECT
        i.id AS individual_id,
        i.species,
        i.grp AS group_id,
        SUM((counts(g.gt))[4]) AS unknown_positions,
        SUM(length(g.gt)) AS total_positions
    FROM individual_genotype g
    JOIN individual i
        ON i.id = g.ind_id
    GROUP BY
        i.id,
        i.species,
        i.grp
)
SELECT
    individual_id,
    s.name AS species,
    group_id,
    unknown_positions,
    total_positions,
    ROUND(
        100.0 * unknown_positions / total_positions,
        4
    ) AS unknown_percentage
FROM individual_missingness m
JOIN species s
    ON s.id = m.species
ORDER BY
    unknown_percentage DESC,
    individual_id
LIMIT 5;

\echo 'Top five individuals'

WITH individual_missingness AS (
    SELECT
        i.id AS individual_id,
        i.species,
        i.grp AS group_id,
        SUM((counts(g.gt))[4]) AS unknown_positions,
        SUM(length(g.gt)) AS total_positions
    FROM individual_genotype g
    JOIN individual i
        ON i.id = g.ind_id
    GROUP BY
        i.id,
        i.species,
        i.grp
)
SELECT
    individual_id,
    s.name AS species,
    group_id,
    unknown_positions,
    total_positions,
    ROUND(
        100.0 * unknown_positions / total_positions,
        4
    ) AS unknown_percentage
FROM individual_missingness m
JOIN species s
    ON s.id = m.species
ORDER BY
    unknown_percentage DESC,
    individual_id
LIMIT 5;
