-- psql -d <db> -f schema.sql -f load.sql   (run from this folder)
\copy species FROM 'species.csv' WITH (FORMAT csv, HEADER true)
\copy individual FROM 'individual.csv' WITH (FORMAT csv, HEADER true)
\copy raw_seq FROM 'raw_seq.tsv'
ANALYZE;
