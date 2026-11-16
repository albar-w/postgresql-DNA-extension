
#include "postgres.h"
#include "fmgr.h"
#include "libpq/pqformat.h"
#include "utils/builtins.h"

#include <errno.h>
#include <limits.h>
#include <stdlib.h>

PG_MODULE_MAGIC;

/*
 * Internal representation:
 * chromosome, inclusive start, inclusive end.
 */
typedef struct GenomicRegion
{
    int32 chrom;
    int32 start;
    int32 end;
} GenomicRegion;

/* Datum conversion helpers for our pass-by-reference type. */
#define DatumGetGenomicRegionP(X) \
    ((GenomicRegion *) DatumGetPointer(X))

#define GenomicRegionPGetDatum(X) \
    PointerGetDatum(X)

#define PG_GETARG_GENOMIC_REGION_P(n) \
    DatumGetGenomicRegionP(PG_GETARG_DATUM(n))

#define PG_RETURN_GENOMIC_REGION_P(x) \
    return GenomicRegionPGetDatum(x)


/* Validate a region and allocate its internal representation. */
static GenomicRegion *
genomic_region_make(int32 chrom, int32 start, int32 end, int sqlstate)
{
    GenomicRegion *region;

    if (chrom < 1)
        ereport(ERROR,
                (errcode(sqlstate),
                 errmsg("chromosome must be a positive integer")));

    if (start < 1)
        ereport(ERROR,
                (errcode(sqlstate),
                 errmsg("region start must be a positive integer")));

    if (end < start)
        ereport(ERROR,
                (errcode(sqlstate),
                 errmsg("region end must be greater than or equal to start")));

    region = (GenomicRegion *) palloc(sizeof(GenomicRegion));

    region->chrom = chrom;
    region->start = start;
    region->end = end;

    return region;
}


/* Skip whitespace while parsing textual input. */
static void
skip_whitespace(char **str)
{
    while (**str == ' ' || **str == '\n' ||
           **str == '\r' || **str == '\t')
        (*str)++;
}


/* Parse a positive 32-bit integer. */
static int32
parse_positive_int32(char **str)
{
    char *endptr;
    long value;

    skip_whitespace(str);

    errno = 0;
    value = strtol(*str, &endptr, 10);

    if (*str == endptr || errno == ERANGE ||
        value < 1 || value > INT_MAX)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("invalid positive integer in genomic_region")));

    *str = endptr;

    return (int32) value;
}


/* Expect a specific separator character. */
static void
expect_character(char **str, char expected)
{
    skip_whitespace(str);

    if (**str != expected)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("invalid genomic_region syntax"),
                 errhint("Expected format: chromosome:start-end")));

    (*str)++;
}


/* Parse chromosome:start-end. */
static GenomicRegion *
genomic_region_parse(char *str)
{
    int32 chrom;
    int32 start;
    int32 end;

    char *cursor = str;

    chrom = parse_positive_int32(&cursor);

    expect_character(&cursor, ':');

    start = parse_positive_int32(&cursor);

    skip_whitespace(&cursor);
    if (*cursor == '-')
    {
        cursor++;
        end = parse_positive_int32(&cursor);
    }
    else
        end = start;

    skip_whitespace(&cursor);

    if (*cursor != '\0')
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("unexpected characters in genomic_region input")));

    return genomic_region_make(
        chrom, start, end, ERRCODE_INVALID_TEXT_REPRESENTATION);
}


/* Convert the internal representation to chromosome:start-end. */
static char *
genomic_region_to_string(const GenomicRegion *region)
{
    return psprintf("%d:%d-%d",
                    region->chrom,
                    region->start,
                    region->end);
}


/* Input function: text -> genomic_region. */
PG_FUNCTION_INFO_V1(genomic_region_in);

Datum
genomic_region_in(PG_FUNCTION_ARGS)
{
    char *input = PG_GETARG_CSTRING(0);

    PG_RETURN_GENOMIC_REGION_P(genomic_region_parse(input));
}


/* Output function: genomic_region -> text representation. */
PG_FUNCTION_INFO_V1(genomic_region_out);

Datum
genomic_region_out(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    char *output = genomic_region_to_string(region);

    PG_FREE_IF_COPY(region, 0);

    PG_RETURN_CSTRING(output);
}


/* Explicit conversion: text -> genomic_region. */
PG_FUNCTION_INFO_V1(genomic_region_cast_from_text);

Datum
genomic_region_cast_from_text(PG_FUNCTION_ARGS)
{
    text *input = PG_GETARG_TEXT_PP(0);
    char *str = text_to_cstring(input);

    PG_RETURN_GENOMIC_REGION_P(genomic_region_parse(str));
}


/* Explicit conversion: genomic_region -> text. */
PG_FUNCTION_INFO_V1(genomic_region_cast_to_text);

Datum
genomic_region_cast_to_text(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    char *str = genomic_region_to_string(region);
    text *output = cstring_to_text(str);

    PG_FREE_IF_COPY(region, 0);

    PG_RETURN_TEXT_P(output);
}


/* SQL constructor: genomic_region(chromosome, start, end). */
PG_FUNCTION_INFO_V1(genomic_region_constructor);

Datum
genomic_region_constructor(PG_FUNCTION_ARGS)
{
    int32 chrom = PG_GETARG_INT32(0);
    int32 start = PG_GETARG_INT32(1);
    int32 end = PG_GETARG_INT32(2);

    PG_RETURN_GENOMIC_REGION_P(
        genomic_region_make(
            chrom, start, end, ERRCODE_INVALID_PARAMETER_VALUE));
}


/* Binary receive function. */
PG_FUNCTION_INFO_V1(genomic_region_recv);

Datum
genomic_region_recv(PG_FUNCTION_ARGS)
{
    StringInfo buffer = (StringInfo) PG_GETARG_POINTER(0);

    int32 chrom = (int32) pq_getmsgint(buffer, 4);
    int32 start = (int32) pq_getmsgint(buffer, 4);
    int32 end = (int32) pq_getmsgint(buffer, 4);

    pq_getmsgend(buffer);

    PG_RETURN_GENOMIC_REGION_P(
        genomic_region_make(
            chrom, start, end, ERRCODE_INVALID_BINARY_REPRESENTATION));
}


/* Binary send function. */
PG_FUNCTION_INFO_V1(genomic_region_send);

Datum
genomic_region_send(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);

    StringInfoData buffer;

    pq_begintypsend(&buffer);

    pq_sendint32(&buffer, region->chrom);
    pq_sendint32(&buffer, region->start);
    pq_sendint32(&buffer, region->end);

    PG_FREE_IF_COPY(region, 0);

    PG_RETURN_BYTEA_P(pq_endtypsend(&buffer));
}


/* Accessor: chromosome. */
PG_FUNCTION_INFO_V1(genomic_region_chrom);

Datum
genomic_region_chrom(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    int32 result = region->chrom;

    PG_FREE_IF_COPY(region, 0);

    PG_RETURN_INT32(result);
}


/* Accessor: start position. */
PG_FUNCTION_INFO_V1(genomic_region_start);

Datum
genomic_region_start(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    int32 result = region->start;

    PG_FREE_IF_COPY(region, 0);

    PG_RETURN_INT32(result);
}


/* Accessor: end position. */
PG_FUNCTION_INFO_V1(genomic_region_end);

Datum
genomic_region_end(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    int32 result = region->end;

    PG_FREE_IF_COPY(region, 0);

    PG_RETURN_INT32(result);
}


/* Overlap operator: region1 && region2. */
PG_FUNCTION_INFO_V1(genomic_region_overlap);

Datum
genomic_region_overlap(PG_FUNCTION_ARGS)
{
    GenomicRegion *r1 = PG_GETARG_GENOMIC_REGION_P(0);
    GenomicRegion *r2 = PG_GETARG_GENOMIC_REGION_P(1);

    bool result =
        (r1->chrom == r2->chrom) &&
        (r1->start <= r2->end) &&
        (r2->start <= r1->end);

    PG_FREE_IF_COPY(r1, 0);
    PG_FREE_IF_COPY(r2, 1);

    PG_RETURN_BOOL(result);
}


/* Equality operator: region1 = region2. */
PG_FUNCTION_INFO_V1(genomic_region_eq);

Datum
genomic_region_eq(PG_FUNCTION_ARGS)
{
    GenomicRegion *r1 = PG_GETARG_GENOMIC_REGION_P(0);
    GenomicRegion *r2 = PG_GETARG_GENOMIC_REGION_P(1);

    bool result =
        (r1->chrom == r2->chrom) &&
        (r1->start == r2->start) &&
        (r1->end == r2->end);

    PG_FREE_IF_COPY(r1, 0);
    PG_FREE_IF_COPY(r2, 1);

    PG_RETURN_BOOL(result);
}


/* Containment operator: region1 @> region2. */
PG_FUNCTION_INFO_V1(genomic_region_contains);

Datum
genomic_region_contains(PG_FUNCTION_ARGS)
{
    GenomicRegion *r1 = PG_GETARG_GENOMIC_REGION_P(0);
    GenomicRegion *r2 = PG_GETARG_GENOMIC_REGION_P(1);

    bool result =
        (r1->chrom == r2->chrom) &&
        (r1->start <= r2->start) &&
        (r1->end >= r2->end);

    PG_FREE_IF_COPY(r1, 0);
    PG_FREE_IF_COPY(r2, 1);

    PG_RETURN_BOOL(result);
}


/* Contained-by operator: region1 <@ region2. */
PG_FUNCTION_INFO_V1(genomic_region_contained_by);

Datum
genomic_region_contained_by(PG_FUNCTION_ARGS)
{
    GenomicRegion *r1 = PG_GETARG_GENOMIC_REGION_P(0);
    GenomicRegion *r2 = PG_GETARG_GENOMIC_REGION_P(1);

    bool result =
        (r1->chrom == r2->chrom) &&
        (r1->start >= r2->start) &&
        (r1->end <= r2->end);

    PG_FREE_IF_COPY(r1, 0);
    PG_FREE_IF_COPY(r2, 1);

    PG_RETURN_BOOL(result);
}
