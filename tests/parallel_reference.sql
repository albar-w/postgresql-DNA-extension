\set ON_ERROR_STOP on
-- A real table permits worker scans; temporary tables do not.
CREATE TABLE parallel_reference_test AS
SELECT dna('1:1-1000'::genomic_region,
           repeat(CASE WHEN n % 3 = 0 THEN 'TCGT' ELSE 'ACGT' END,250)) AS seq
FROM generate_series(1,20000) n;
ANALYZE parallel_reference_test;
SET max_parallel_workers_per_gather = 0;
CREATE TEMP TABLE serial_reference_test AS
SELECT reference(seq)::text AS seq FROM parallel_reference_test;
SET max_parallel_workers_per_gather = 4;
SET min_parallel_table_scan_size = 0;
SET parallel_setup_cost = 0;
SET parallel_tuple_cost = 0;
EXPLAIN (ANALYZE, BUFFERS)
SELECT reference(seq) FROM parallel_reference_test;
DO $$ BEGIN
IF (SELECT reference(seq)::text FROM parallel_reference_test) IS DISTINCT FROM
   (SELECT seq FROM serial_reference_test) THEN
RAISE EXCEPTION 'serial and parallel reference results differ';
END IF; END $$;
DROP TABLE parallel_reference_test;
RESET max_parallel_workers_per_gather;
RESET min_parallel_table_scan_size;
RESET parallel_setup_cost;
RESET parallel_tuple_cost;
