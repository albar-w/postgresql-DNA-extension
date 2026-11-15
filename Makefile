EXTENSION = population_genomics
MODULE_big = population_genomics

OBJS = src/genomic_region.o src/dna.o src/genotype.o src/aggregates.o

DATA = sql/population_genomics--1.0.sql

PG_CONFIG ?= pg_config
PGXS = $(shell $(PG_CONFIG) --pgxs)
include $(PGXS)
