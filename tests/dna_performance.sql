\set ON_ERROR_STOP on
-- Persist a large datum so TOAST access is measured, not constant folding.
CREATE TEMP TABLE dna_performance AS
SELECT dna('1:1-5000000'::genomic_region, repeat('ACGT',1250000)) AS seq;
EXPLAIN (ANALYZE, BUFFERS) SELECT length(seq) FROM dna_performance;
EXPLAIN (ANALYZE, BUFFERS) SELECT substr(seq, '1:100-109'::genomic_region) FROM dna_performance;
EXPLAIN (ANALYZE, BUFFERS) SELECT length(seq::text) FROM dna_performance;
