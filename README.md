# Population Genomics — PostgreSQL Extension

**Course:** INFO-H417 — Database System Architecture  
**Academic year:** 2026–2027  
**Project:** Population Genomics

## 1. Overview

This project implements a PostgreSQL C extension for storing, processing, and querying population-genomics data.

The extension introduces three custom data types:

- `genomic_region`: chromosome identifier and inclusive start/end coordinates.
- `dna`: a variable-length DNA sequence associated with a genomic region.
- `genotype`: a run-length-encoded sequence of per-position genotype values.

It also implements two aggregates:

- `reference(dna)`: computes a consensus reference sequence.
- `genetic_distance(genotype, genotype)`: computes normalized genetic distance across genotype pairs.

A GIN operator class supports indexed genotype pattern containment using `@>`.

## 2. Repository structure

```text
Population_Genomics/
├── .gitignore
├── Makefile
├── population_genomics.control
├── README.md
├── src/
│   ├── genomic_region.c
│   ├── dna.c
│   ├── genotype.c
│   └── aggregates.c
├── sql/
│   ├── population_genomics--1.0.sql
│   ├── populate_typed.sql
│   └── validate_dataset.sql
├── dataset/
│   ├── README.txt
│   ├── schema.sql
│   ├── load.sql
│   ├── tables.sql
│   ├── species.csv
│   ├── individual.csv
│   └── raw_seq.tsv.gz
├── tests/
│   └── test_population_genomics.sql
├── queries/
│   ├── q1.sql
│   ├── q2.sql
│   ├── q3.sql
│   ├── q4.sql
│   └── q5.sql
└── results/
    ├── q1_execution.txt
    ├── q2_execution.txt
    ├── q3_execution.txt
    ├── q4_execution.txt
    └── q5_execution.txt
```

## 3. Requirements

- PostgreSQL 16, with server development headers and PGXS.
- A C compiler and `make`.
- `pg_config` configured for the same PostgreSQL installation as the server.

Check the PostgreSQL installation:

    pg_config --version
    pg_config --pgxs

## 4. Build and install

Run these commands from the project root:

    make clean
    make
    sudo make install

Create a database and install the extension:

    CREATE DATABASE population_genomics;

Connect to that database and execute:

    CREATE EXTENSION population_genomics;

The extension is defined by `population_genomics.control` and `sql/population_genomics--1.0.sql`.


## 5. Load the dataset

The supplied dataset contains three species:

| Species | Individuals | Chromosomes |
|---|---:|---:|
| Wolf | 300 | 3 |
| Fox | 120 | 2 |
| Jackal | 120 | 4 |
| **Total** | **540** | **9 species/chromosome combinations** |

The raw data contains both DNA copies for each chromosome of every individual. `N` denotes an unreadable nucleotide. The dataset is stored as `dataset/raw_seq.tsv.gz` to reduce repository size.

First, decompress the dataset and create the raw relational schema and load the CSV/TSV files. Run the loader from the dataset directory because its `\copy` commands use relative paths:

    cd dataset
    gunzip -k raw_seq.tsv.gz
    psql -d population_genomics -f schema.sql -f load.sql
    cd ..

Install the extension if it has not already been installed:

    psql -d population_genomics -c "CREATE EXTENSION population_genomics;"

Create the custom-type tables:

    psql -d population_genomics -f dataset/tables.sql

Populate the typed tables:

    psql -d population_genomics -f sql/populate_typed.sql

The population script is intended to run once on empty typed tables. It converts raw sequences to `dna`, computes reference sequences, derives genotypes, analyzes the tables, and commits the transaction.

Validate the loaded data:

    psql -d population_genomics -f sql/validate_dataset.sql



## 6. Custom data types

### 6.1 `genomic_region`

Represents a chromosome interval using the format:

    chromosome:start-end

Coordinates are inclusive. The type provides constructors, accessors, text and binary I/O, equality, overlap (`&&`), containment (`@>`), and contained-by (`<@`) operations.

### 6.2 `dna`

Stores a genomic region and its nucleotide sequence in a variable-length PostgreSQL datum.

Supported operations include:

- `dna(genomic_region, text)`
- `region(dna)`
- `length(dna)`
- `substr(dna, genomic_region)`

DNA bases are stored in uppercase. Supported symbols are `A`, `C`, `G`, `T`, and `N`.

The implementation uses PostgreSQL TOAST-aware storage and slicing so that operations such as length and substring do not require unnecessary full-value materialization.

### 6.3 `genotype`

Stores genotype values using run-length encoding (RLE).

| Value | Meaning |
|---|---|
| `0` | Both copies match the reference |
| `1` | One copy differs from the reference |
| `2` | Both copies differ from the reference |
| `?` | At least one copy is unknown |

Supported operations include:

- `genotype(dna, dna, dna)`
- `region(genotype)`
- `length(genotype)`
- `get(genotype, integer)`
- `substr(genotype, genomic_region)`
- `counts(genotype)`
- Pattern containment with `@>`

For pattern containment, `?` is a wildcard. Concrete pattern values must match the corresponding stored genotype values.

The GIN operator class indexes concrete genotype values by genomic position. Its consistent function rechecks candidate matches to preserve correctness.



## 7. Aggregates

### 7.1 Reference sequence

`reference(dna)` computes a per-position consensus over DNA sequences covering the same region.

Unknown bases are ignored when counting nucleotides. Ties are resolved deterministically in the order `A`, `C`, `G`, `T`. Positions without any known base are represented by `N`.

The aggregate implements transition, combine, serialize, deserialize, and final functions and is declared parallel safe.

### 7.2 Genetic distance

`genetic_distance(g1, g2)` is an aggregate over pairs of genotype values.

For positions where both genotypes are known, it accumulates the absolute difference between genotype values. Unknown positions are excluded.

The normalized distance is:

    d = sum(|g1[i] - g2[i]| for i in K) / (2 * |K|)

where `K` is the set of positions known in both genotypes.

The result ranges from 0 to 1. If no positions are jointly known, the result is `NULL`.

The aggregate supports parallel partial aggregation through transition, combine, serialize, deserialize, and final functions.



## 8. Automated tests

Run the functional test suite against a database where the extension is installed:

    psql -d population_genomics -f tests/test_population_genomics.sql

The suite checks:

- Genomic region construction and operators
- DNA construction, length, and substring
- Reference consensus and tie handling
- DNA-to-genotype conversion
- Genotype accessors and wildcard containment
- Genetic distance calculations
- GIN index creation and query correctness

The test script stops on the first SQL error. The complete functional test suite passed in the recorded test run.

## 9. Query experiments

The five SQL workloads are in `queries/`. Their execution plans and results are saved in `results/`.

| Query | Experiment |
|---|---|
| Q1 | Rare wolf genotype pattern search with sequential scan versus GIN index |
| Q2 | Ranking wolves by genetic distance to a reference individual |
| Q3 | Serial versus parallel reference sequence construction |
| Q4 | Individuals with the highest proportion of unknown genotype positions |
| Q5 | Storage comparison between custom DNA/genotype types and text representations |

### Main observations

- **Q1:** The GIN plan returned 48 matching wolves and ran approximately 9.16 times faster than the sequential-scan plan in the recorded run.
- **Q2:** The three closest wolves to the selected reference individual all belonged to group 1.
- **Q3:** The parallel plan launched three workers and parallelized scans and the join, but was approximately 1.5% slower than the serial plan in the recorded dataset run. The final reference aggregate remained above the `Gather` node, so this workload did not demonstrate partial/final parallel aggregation.
- **Q4:** The five individuals with the highest unknown-position proportions were wolf IDs 40–44, all in group 1. This is an observed pattern in the supplied dataset and does not establish causality.
- **Q5:** RLE genotype storage was approximately 91.93%–97.60% smaller than the corresponding text representation in the recorded measurements. DNA storage was close to its text representation in size.

Execution times are environment-dependent. The saved result files contain the detailed plans, buffer statistics, and query outputs.

`pg_column_size` measures datum size, not complete table or index overhead.



## 10. Reproducibility notes

- Build against the same PostgreSQL major version used by the server.
- From the repository root, run `cd dataset && gunzip -k raw_seq.tsv.gz` before loading.
- Run the raw loader from `dataset/` because it uses relative `\copy` paths.
- Install the extension before creating the typed tables.
- Run `sql/populate_typed.sql` only once on empty typed tables.
- Run Q1–Q5 after the typed data has been populated.
- The recorded benchmark times depend on hardware, PostgreSQL configuration, cache state, and planner decisions.
- The result files document the actual recorded environment and should not be interpreted as universal performance guarantees.

