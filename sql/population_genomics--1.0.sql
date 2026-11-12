
-- Population Genomics extension
-- Custom genomic_region base type and its operators.

-- First declare a shell type so that the I/O functions
-- can refer to genomic_region before it is fully defined.
CREATE TYPE genomic_region;


-- Input function.
CREATE FUNCTION genomic_region_in(cstring)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genomic_region_in'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Output function.
CREATE FUNCTION genomic_region_out(genomic_region)
RETURNS cstring
AS 'MODULE_PATHNAME', 'genomic_region_out'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Binary receive function.
CREATE FUNCTION genomic_region_recv(internal)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genomic_region_recv'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Binary send function.
CREATE FUNCTION genomic_region_send(genomic_region)
RETURNS bytea
AS 'MODULE_PATHNAME', 'genomic_region_send'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Complete the base type definition.
CREATE TYPE genomic_region (
    INTERNALLENGTH = 12,
    INPUT = genomic_region_in,
    OUTPUT = genomic_region_out,
    RECEIVE = genomic_region_recv,
    SEND = genomic_region_send,
    ALIGNMENT = int4,
    STORAGE = plain
);


-- Conversion from text to genomic_region.
CREATE FUNCTION genomic_region(text)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genomic_region_cast_from_text'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Conversion from genomic_region to text.
CREATE FUNCTION text(genomic_region)
RETURNS text
AS 'MODULE_PATHNAME', 'genomic_region_cast_to_text'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE CAST (text AS genomic_region)
WITH FUNCTION genomic_region(text) AS IMPLICIT;

CREATE CAST (genomic_region AS text)
WITH FUNCTION text(genomic_region);


-- Constructor.
CREATE FUNCTION genomic_region(integer, integer, integer)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genomic_region_constructor'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Accessor functions.
CREATE FUNCTION chrom(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_chrom'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION start(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_start'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION "end"(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_end'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- Overlap operator: &&.
CREATE FUNCTION genomic_region_overlap(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_overlap'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR && (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_overlap,
    COMMUTATOR = &&
);


-- Equality operator: =.
CREATE FUNCTION genomic_region_eq(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_eq'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR = (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_eq,
    COMMUTATOR = =
);


-- Contains operator: @>.
CREATE FUNCTION genomic_region_contains(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_contains'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR @> (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_contains,
    COMMUTATOR = <@
);


-- Contained-by operator: <@.
CREATE FUNCTION genomic_region_contained_by(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_contained_by'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR <@ (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_contained_by,
    COMMUTATOR = @>
);

-- ============================================================
-- DNA custom type
-- ============================================================

CREATE TYPE dna;

CREATE FUNCTION dna_in(cstring)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_in'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION dna_out(dna)
RETURNS cstring
AS 'MODULE_PATHNAME', 'dna_out'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION dna_recv(internal)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_recv'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION dna_send(dna)
RETURNS bytea
AS 'MODULE_PATHNAME', 'dna_send'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE dna (
    INTERNALLENGTH = variable,
    INPUT = dna_in,
    OUTPUT = dna_out,
    RECEIVE = dna_recv,
    SEND = dna_send,
    ALIGNMENT = int4,
    STORAGE = external
);

CREATE FUNCTION dna(genomic_region, text)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_constructor'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION region(dna)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'dna_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION length(dna)
RETURNS integer
AS 'MODULE_PATHNAME', 'dna_length'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION substr(dna, genomic_region)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_substr'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;
