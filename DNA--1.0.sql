-- complain if script is sourced in psql, rather than via CREATE EXTENSION
\echo Use "CREATE EXTENSION DNA" to load this file. \quit

/******************************************************************************
 * Input/Output
 ******************************************************************************/

CREATE OR REPLACE FUNCTION genomic_region_in(cstring)
  RETURNS genomic_region
  AS 'MODULE_PATHNAME'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OR REPLACE FUNCTION genomic_region_out(genomic_region)
  RETURNS cstring
  AS 'MODULE_PATHNAME'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE OR REPLACE FUNCTION genomic_region_recv(internal)
  RETURNS complex
  AS 'MODULE_PATHNAME'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OR REPLACE FUNCTION genomic_region_send(complex)
  RETURNS bytea
  AS 'MODULE_PATHNAME'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

*/

CREATE TYPE genomic_region (
  internallength = 12,
  input          = genomic_region_in,
  output         = genomic_region_out,
  receive        = genomic_region_recv,
  send           = genomic_region_send,
  alignment      = integer
);

CREATE OR REPLACE FUNCTION genomic_region(text)
  RETURNS genomic_region
  AS 'MODULE_PATHNAME', 'genomic_region_cast_from_text'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OR REPLACE FUNCTION text(genomic_region)
  RETURNS text
  AS 'MODULE_PATHNAME', 'genomic_region_cast_to_text'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE CAST (text as genomic_region) WITH FUNCTION genomic_region(text) AS IMPLICIT;
CREATE CAST (genomic_region as text) WITH FUNCTION text(genomic_region);


CREATE FUNCTION genomic_region(integer, integer, integer)
  RETURNS genomic_region
  AS 'MODULE_PATHNAME', 'genomic_region_constructor'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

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


CREATE FUNCTION genomic_region_overlap(genomic_region, genomic_region)
  RETURNS boolean
  AS 'MODULE_PATHNAME', 'genomic_region_overlap'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR && (
  LEFTARG = genomic_region, RIGHTARG = genomic_region,
  PROCEDURE = genomic_region_overlap,
  COMMUTATOR = &&
);

CREATE FUNCTION genomic_region_eq(genomic_region, genomic_region)
  RETURNS boolean
  AS 'MODULE_PATHNAME', 'genomic_region_eq'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR = (
  LEFTARG = genomic_region, RIGHTARG = genomic_region,
  PROCEDURE = genomic_region_eq,
  COMMUTATOR = =
);

CREATE FUNCTION genomic_region_lt(genomic_region, genomic_region)
  RETURNS boolean
  AS 'MODULE_PATHNAME', 'genomic_region_lt'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR @> (
  LEFTARG = genomic_region, RIGHTARG = genomic_region,
  PROCEDURE = genomic_region_lt,
  COMMUTATOR = <@
);

CREATE FUNCTION genomic_region_rt(genomic_region, genomic_region)
  RETURNS boolean
  AS 'MODULE_PATHNAME', 'genomic_region_rt'
  LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR <@ (
  LEFTARG = genomic_region, RIGHTARG = genomic_region,
  PROCEDURE = genomic_region_rt,
  COMMUTATOR = @>
);