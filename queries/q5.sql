\echo 'Q5: Compare custom DNA and genotype storage with text representations'

\echo 'Execution plan and storage measurements'

EXPLAIN (ANALYZE, BUFFERS)
WITH storage_values AS (
    SELECT
        i.species,
        'DNA'::text AS data_type,
        pg_column_size(d.seq)::bigint AS custom_bytes,
        pg_column_size(d.seq::text)::bigint AS text_bytes
    FROM individual_seq d
    JOIN individual i
        ON i.id = d.ind_id

    UNION ALL

    SELECT
        i.species,
        'Genotype'::text AS data_type,
        pg_column_size(g.gt)::bigint AS custom_bytes,
        pg_column_size(g.gt::text)::bigint AS text_bytes
    FROM individual_genotype g
    JOIN individual i
        ON i.id = g.ind_id
)
SELECT
    s.name AS species,
    storage.data_type,
    COUNT(*) AS number_of_values,
    SUM(storage.custom_bytes) AS custom_total_bytes,
    SUM(storage.text_bytes) AS text_total_bytes,
    ROUND(AVG(storage.custom_bytes), 2) AS custom_avg_bytes,
    ROUND(AVG(storage.text_bytes), 2) AS text_avg_bytes,
    ROUND(
        100.0 * (1 - SUM(storage.custom_bytes)::numeric /
        NULLIF(SUM(storage.text_bytes), 0)),
        2
    ) AS storage_reduction_percent,
    ROUND(
        SUM(storage.text_bytes)::numeric /
        NULLIF(SUM(storage.custom_bytes), 0),
        2
    ) AS text_to_custom_ratio
FROM storage_values storage
JOIN species s
    ON s.id = storage.species
GROUP BY
    s.name,
    storage.data_type
ORDER BY
    s.name,
    storage.data_type;

\echo 'Storage comparison results'

WITH storage_values AS (
    SELECT
        i.species,
        'DNA'::text AS data_type,
        pg_column_size(d.seq)::bigint AS custom_bytes,
        pg_column_size(d.seq::text)::bigint AS text_bytes
    FROM individual_seq d
    JOIN individual i ON i.id = d.ind_id

    UNION ALL

    SELECT
        i.species,
        'Genotype'::text AS data_type,
        pg_column_size(g.gt)::bigint AS custom_bytes,
        pg_column_size(g.gt::text)::bigint AS text_bytes
    FROM individual_genotype g
    JOIN individual i ON i.id = g.ind_id
)
SELECT
    s.name AS species,
    storage.data_type,
    COUNT(*) AS number_of_values,
    SUM(storage.custom_bytes) AS custom_total_bytes,
    SUM(storage.text_bytes) AS text_total_bytes,
    ROUND(AVG(storage.custom_bytes), 2) AS custom_avg_bytes,
    ROUND(AVG(storage.text_bytes), 2) AS text_avg_bytes,
    ROUND(
        100.0 * (1 - SUM(storage.custom_bytes)::numeric /
        NULLIF(SUM(storage.text_bytes), 0)),
        2
    ) AS storage_reduction_percent,
    ROUND(
        SUM(storage.text_bytes)::numeric /
        NULLIF(SUM(storage.custom_bytes), 0),
        2
    ) AS text_to_custom_ratio
FROM storage_values storage
JOIN species s ON s.id = storage.species
GROUP BY s.name, storage.data_type
ORDER BY s.name, storage.data_type;

\echo 'End of Q5'
