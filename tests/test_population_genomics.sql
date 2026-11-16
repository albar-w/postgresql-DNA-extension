\set ON_ERROR_STOP on

\echo 'Testing Population Genomics extension'

CREATE OR REPLACE FUNCTION pg_temp.assert_true(
    condition boolean,
    message text
)
RETURNS void
LANGUAGE plpgsql
AS $$
BEGIN
    IF condition IS DISTINCT FROM TRUE THEN
        RAISE EXCEPTION 'Test failed: %', message;
    END IF;
    RAISE NOTICE 'PASS: %', message;
END;
$$;

\echo '1. genomic_region tests'

SELECT pg_temp.assert_true(
    chrom(genomic_region(2, 100, 200)) = 2
    AND start(genomic_region(2, 100, 200)) = 100
    AND "end"(genomic_region(2, 100, 200)) = 200,
    'genomic_region constructor and accessors'
);

SELECT pg_temp.assert_true(
    genomic_region('1:100-200') && genomic_region('1:200-300'),
    'genomic_region endpoint overlap'
);

SELECT pg_temp.assert_true(
    genomic_region('1:100-300') @> genomic_region('1:150-200')
    AND genomic_region('1:150-200') <@ genomic_region('1:100-300'),
    'genomic_region containment'
);

\echo '2. DNA tests'

SELECT pg_temp.assert_true(
    length(dna(genomic_region(1, 1, 8), 'ACGTNACG')) = 8,
    'DNA constructor and length'
);

SELECT pg_temp.assert_true(
    substr(
        dna(genomic_region(1, 1, 8), 'ACGTNACG'),
        genomic_region(1, 3, 6)
    )::text = '1:3-6 GTNA',
    'DNA substring'
);

\echo '3. Reference aggregate tests'

SELECT pg_temp.assert_true(
    (
        SELECT reference(seq)::text = '1:1-4 ACGT'
        FROM (
            VALUES
                ('1:1-4 ACGT'::dna),
                ('1:1-4 ACGT'::dna)
        ) AS samples(seq)
    ),
    'reference aggregate consensus'
);

SELECT pg_temp.assert_true(
    (
        SELECT reference(seq)::text = '1:1-4 ACGT'
        FROM (
            VALUES
                ('1:1-4 ACGT'::dna),
                ('1:1-4 TCGT'::dna)
        ) AS samples(seq)
    ),
    'reference aggregate tie handling'
);

\echo '4. Genotype conversion and accessor tests'

SELECT pg_temp.assert_true(
    genotype(
        '1:1-8 AGGANAAA'::dna,
        '1:1-8 ATAGANAA'::dna,
        '1:1-8 AAAAAAAA'::dna
    )::text = '1:1-8 0211??00',
    'DNA copies to genotype conversion'
);

SELECT pg_temp.assert_true(
    length('1:1-8 0211??00'::genotype) = 8
    AND counts('1:1-8 0211??00'::genotype) = ARRAY[3,2,1,2]::bigint[],
    'genotype length and counts'
);

SELECT pg_temp.assert_true(
    get('1:1-8 0211??00'::genotype, 1) = 0
    AND get('1:1-8 0211??00'::genotype, 5) IS NULL,
    'genotype positional lookup and unknown handling'
);

SELECT pg_temp.assert_true(
    substr(
        '1:1-8 0211??00'::genotype,
        genomic_region(1, 2, 5)
    )::text = '1:2-5 211?',
    'genotype substring'
);

\echo '5. Genotype containment tests'

SELECT pg_temp.assert_true(
    '1:1-8 0211??00'::genotype
        @> '1:2-5 211?'::genotype,
    'genotype wildcard pattern containment'
);

\echo '6. Genetic distance aggregate tests'

SELECT pg_temp.assert_true(
    abs(
        genetic_distance(
            '1:1-10 0000000010'::genotype,
            '1:1-10 00100001?0'::genotype
        ) - 0.1111111111111111
    ) < 0.000001,
    'genetic_distance with unknown positions'
);

SELECT pg_temp.assert_true(
    genetic_distance(
        '1:1-4 0000'::genotype,
        '1:1-4 2222'::genotype
    ) = 1.0,
    'genetic_distance maximum distance'
);

\echo '7. GIN index tests'

CREATE TEMP TABLE genotype_gin_test (
    id integer,
    gt genotype
);

INSERT INTO genotype_gin_test VALUES
    (1, '1:1-8 00000000'),
    (2, '1:1-8 01000000'),
    (3, '1:1-8 02000000'),
    (4, '1:1-8 11111111');

CREATE INDEX genotype_gin_test_idx
ON genotype_gin_test USING GIN (gt);

SELECT pg_temp.assert_true(
    (
        SELECT array_agg(id ORDER BY id)
        FROM genotype_gin_test
        WHERE gt @> '1:1-8 01000000'::genotype
    ) = ARRAY[2],
    'GIN-indexed genotype containment result'
);

\echo 'All Population Genomics tests passed'

SELECT pg_temp.assert_true('2:7'::genomic_region = '2:7-7'::genomic_region,
    'single-position genomic region');

-- Compare exact results for zero-only and wildcard-only indexed searches.
SET enable_seqscan = off;
EXPLAIN (ANALYZE, BUFFERS)
SELECT id FROM genotype_gin_test WHERE gt @> '1:1-8 ????????'::genotype;
SELECT pg_temp.assert_true(
    (SELECT array_agg(id ORDER BY id) FROM genotype_gin_test
     WHERE gt @> '1:1-8 00000000'::genotype) = ARRAY[1],
    'GIN zero-only pattern includes genotypes without index keys');
SELECT pg_temp.assert_true(
    (SELECT array_agg(id ORDER BY id) FROM genotype_gin_test
     WHERE gt @> '1:1-8 ????????'::genotype) = ARRAY[1,2,3,4],
    'GIN wildcard-only pattern includes every matching row');
RESET enable_seqscan;
\echo 'Extended tests passed'
