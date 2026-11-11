EXTENSION   = DNA
MODULES 	= DNA
DATA        = DNA--1.0.sql DNA.control

PG_CONFIG ?= pg_config
PGXS = $(shell $(PG_CONFIG) --pgxs)
include $(PGXS)
