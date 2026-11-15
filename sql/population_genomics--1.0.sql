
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


-- ============================================================
-- Reference DNA aggregate
-- ============================================================

CREATE FUNCTION reference_transfn(internal, dna)
RETURNS internal
AS 'MODULE_PATHNAME', 'reference_transfn'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION reference_combine(internal, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'reference_combine'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION reference_final(internal)
RETURNS dna
AS 'MODULE_PATHNAME', 'reference_final'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION reference_serialize(internal)
RETURNS bytea
AS 'MODULE_PATHNAME', 'reference_serialize'
LANGUAGE C STRICT PARALLEL SAFE;

CREATE FUNCTION reference_deserialize(bytea, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'reference_deserialize'
LANGUAGE C PARALLEL SAFE;

CREATE AGGREGATE reference(dna)
(
    SFUNC = reference_transfn,
    STYPE = internal,
    FINALFUNC = reference_final,
    COMBINEFUNC = reference_combine,
    SERIALFUNC = reference_serialize,
    DESERIALFUNC = reference_deserialize,
    PARALLEL = SAFE
);

-- ============================================================
-- Genotype custom type
-- ============================================================

CREATE TYPE genotype;

CREATE FUNCTION genotype_in(cstring)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_in'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_out(genotype)
RETURNS cstring
AS 'MODULE_PATHNAME', 'genotype_out'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_recv(internal)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_recv'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_send(genotype)
RETURNS bytea
AS 'MODULE_PATHNAME', 'genotype_send'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE genotype (
    INTERNALLENGTH = variable,
    INPUT = genotype_in,
    OUTPUT = genotype_out,
    RECEIVE = genotype_recv,
    SEND = genotype_send,
    ALIGNMENT = int4,
    STORAGE = extended
);

-- ============================================================
-- DNA copies to genotype conversion
-- ============================================================

CREATE FUNCTION genotype(dna, dna, dna)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_from_dna'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

-- ============================================================
-- Genotype accessors
-- ============================================================

CREATE FUNCTION region(genotype)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genotype_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION length(genotype)
RETURNS integer
AS 'MODULE_PATHNAME', 'genotype_length'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

-- ============================================================
-- Genotype value lookup
-- ============================================================

CREATE FUNCTION get(genotype, integer)
RETURNS smallint
AS 'MODULE_PATHNAME', 'genotype_get'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

-- ============================================================
-- Genotype substring
-- ============================================================

CREATE FUNCTION substr(genotype, genomic_region)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_substr'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

-- ============================================================
-- Genotype value counts
-- ============================================================

CREATE FUNCTION counts(genotype)
RETURNS bigint[]
AS 'MODULE_PATHNAME', 'genotype_counts'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


-- ============================================================
-- Genotype pattern containment operator
-- ============================================================

CREATE FUNCTION genotype_contains(genotype, genotype)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genotype_contains'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR @> (
    LEFTARG = genotype,
    RIGHTARG = genotype,
    PROCEDURE = genotype_contains
);

-- ============================================================
-- Genotype GIN index support
-- ============================================================

CREATE FUNCTION genotype_gin_extract_value(genotype, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'genotype_gin_extract_value'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_gin_extract_query(
    genotype,
    internal,
    smallint,
    internal,
    internal,
    internal,
    internal
)
RETURNS internal
AS 'MODULE_PATHNAME', 'genotype_gin_extract_query'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_gin_consistent(
    internal,
    smallint,
    genotype,
    integer,
    internal,
    internal,
    internal,
    internal
)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genotype_gin_consistent'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR CLASS genotype_gin_ops
DEFAULT FOR TYPE genotype USING gin AS
    OPERATOR 1 @> (genotype, genotype),
    FUNCTION 2 genotype_gin_extract_value(genotype, internal),
    FUNCTION 3 genotype_gin_extract_query(
        genotype,
        internal,
        smallint,
        internal,
        internal,
        internal,
        internal
    ),
    FUNCTION 4 genotype_gin_consistent(
        internal,
        smallint,
        genotype,
        integer,
        internal,
        internal,
        internal,
        internal
    ),
    STORAGE integer;


-- ============================================================
-- Genetic distance aggregate
-- ============================================================

CREATE FUNCTION genetic_distance_transfn(internal, genotype, genotype)
RETURNS internal
AS 'MODULE_PATHNAME', 'genetic_distance_transfn'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION genetic_distance_combine(internal, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'genetic_distance_combine'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION genetic_distance_final(internal)
RETURNS double precision
AS 'MODULE_PATHNAME', 'genetic_distance_final'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION genetic_distance_serialize(internal)
RETURNS bytea
AS 'MODULE_PATHNAME', 'genetic_distance_serialize'
LANGUAGE C STRICT PARALLEL SAFE;

CREATE FUNCTION genetic_distance_deserialize(bytea, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'genetic_distance_deserialize'
LANGUAGE C PARALLEL SAFE;

CREATE AGGREGATE genetic_distance(genotype, genotype)
(
    SFUNC = genetic_distance_transfn,
    STYPE = internal,
    FINALFUNC = genetic_distance_final,
    COMBINEFUNC = genetic_distance_combine,
    SERIALFUNC = genetic_distance_serialize,
    DESERIALFUNC = genetic_distance_deserialize,
    PARALLEL = SAFE
);
