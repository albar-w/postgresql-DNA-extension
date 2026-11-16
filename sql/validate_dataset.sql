-- Validate raw and custom-type tables after loading and population.

\echo '1. Raw dataset row counts'
SELECT
    (SELECT COUNT(*) FROM species) AS species_count,
    (SELECT COUNT(*) FROM individual) AS individual_count,
    (SELECT COUNT(*) FROM raw_seq) AS raw_sequence_count;

\echo '2. Custom-type table row counts'
SELECT
    (SELECT COUNT(*) FROM individual_seq) AS dna_sequence_count,
    (SELECT COUNT(*) FROM reference_seq) AS reference_count,
    (SELECT COUNT(*) FROM individual_genotype) AS genotype_count;

\echo '3. DNA sequence distribution by species'
SELECT
    s.name AS species,
    COUNT(*) AS dna_sequences,
    COUNT(DISTINCT d.ind_id) AS individuals
FROM individual_seq d
JOIN individual i ON i.id = d.ind_id
JOIN species s ON s.id = i.species
GROUP BY s.name
ORDER BY s.name;

\echo '4. Reference coverage by species and chromosome'
SELECT
    s.name AS species,
    region(r.seq)::text AS chromosome_region,
    length(r.seq) AS sequence_length
FROM reference_seq r
JOIN species s ON s.id = r.species
ORDER BY s.name, region(r.seq)::text;

\echo '5. Genotype distribution by species and chromosome'
SELECT
    s.name AS species,
    region(g.gt)::text AS chromosome_region,
    COUNT(*) AS genotype_count
FROM individual_genotype g
JOIN individual i ON i.id = g.ind_id
JOIN species s ON s.id = i.species
GROUP BY s.name, region(g.gt)::text
ORDER BY s.name, region(g.gt)::text;

\echo '6. Check for missing or duplicate DNA copies'
SELECT COUNT(*) AS invalid_individual_chromosome_pairs
FROM (
    SELECT
        d.ind_id,
        region(d.seq)::text AS chromosome_region
    FROM individual_seq d
    GROUP BY d.ind_id, region(d.seq)::text
    HAVING COUNT(*) <> 2
        OR COUNT(DISTINCT d.copy) <> 2
) invalid_pairs;

\echo '7. Check genotype count per individual/chromosome'
SELECT COUNT(*) AS missing_or_duplicate_genotypes
FROM (
    SELECT
        i.id,
        s.chromosomes[c.chromosome_index] AS expected_region
    FROM individual i
    JOIN species s ON s.id = i.species
    CROSS JOIN LATERAL generate_subscripts(s.chromosomes, 1)
        AS c(chromosome_index)
    LEFT JOIN individual_genotype g
        ON g.ind_id = i.id
       AND region(g.gt)::text = s.chromosomes[c.chromosome_index]
    GROUP BY i.id, s.chromosomes[c.chromosome_index]
    HAVING COUNT(g.ind_id) <> 1
) invalid_genotypes;

\echo '8. Check DNA values against original raw sequences'
SELECT
    COUNT(*) AS compared_sequences,
    COUNT(*) FILTER (
        WHERE d.seq::text <> (s.chromosomes[r.chrom] || ' ' || r.letters)
    ) AS mismatched_sequences
FROM individual_seq d
JOIN raw_seq r
    ON r.ind_id = d.ind_id
   AND r.copy = d.copy
JOIN individual i
    ON i.id = r.ind_id
JOIN species s
    ON s.id = i.species
WHERE region(d.seq)::text = s.chromosomes[r.chrom];
