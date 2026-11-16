-- Populate the custom-type tables from the raw sequence data.
-- Prerequisites:
--   1. schema.sql and load.sql have been executed.
--   2. CREATE EXTENSION population_genomics has succeeded.
--   3. tables.sql has been executed.
--
-- Run once on an empty set of typed tables.

BEGIN;

-- Convert both copies of every chromosome into the custom DNA type.
INSERT INTO individual_seq (ind_id, copy, seq)
SELECT
    r.ind_id,
    r.copy,
    dna(s.chromosomes[r.chrom]::genomic_region, r.letters)
FROM raw_seq r
JOIN individual i
    ON i.id = r.ind_id
JOIN species s
    ON s.id = i.species;

-- Compute one consensus reference sequence per species and chromosome.
INSERT INTO reference_seq (species, seq)
SELECT
    i.species,
    reference(d.seq)
FROM individual_seq d
JOIN individual i
    ON i.id = d.ind_id
GROUP BY
    i.species,
    region(d.seq)::text
ORDER BY
    i.species,
    region(d.seq)::text;

-- Convert the two DNA copies of each individual/chromosome into genotype.
INSERT INTO individual_genotype (ind_id, gt)
SELECT
    a.ind_id,
    genotype(a.seq, b.seq, r.seq)
FROM individual_seq a
JOIN individual_seq b
    ON b.ind_id = a.ind_id
   AND b.copy = 2
   AND region(b.seq)::text = region(a.seq)::text
JOIN individual i
    ON i.id = a.ind_id
JOIN reference_seq r
    ON r.species = i.species
   AND region(r.seq)::text = region(a.seq)::text
WHERE a.copy = 1;

ANALYZE individual_seq;
ANALYZE reference_seq;
ANALYZE individual_genotype;

COMMIT;
