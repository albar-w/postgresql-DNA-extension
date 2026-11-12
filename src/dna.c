#include "postgres.h"
#include "access/detoast.h"
#include "fmgr.h"
#include "libpq/pqformat.h"
#include "utils/builtins.h"
#include "varatt.h"

#include <ctype.h>
#include <limits.h>
#include <stddef.h>
#include <string.h>


/*
 * The genomic_region type is represented by three int32 values.
 * This layout must remain consistent with genomic_region.c.
 */
typedef struct GenomicRegion
{
    int32 chrom;
    int32 start;
    int32 end;
} GenomicRegion;

/*
 * Variable-length DNA representation.
 *
 * vl_len_ : PostgreSQL varlena header
 * chrom   : chromosome number
 * start   : inclusive genomic start position
 * end     : inclusive genomic end position
 * letters : DNA sequence, stored in uppercase
 */
typedef struct Dna
{
    int32 vl_len_;
    int32 chrom;
    int32 start;
    int32 end;
    char letters[FLEXIBLE_ARRAY_MEMBER];
} Dna;

/* Functions implemented in genomic_region.c. */
extern Datum genomic_region_in(PG_FUNCTION_ARGS);
extern Datum genomic_region_out(PG_FUNCTION_ARGS);
extern Datum genomic_region_constructor(PG_FUNCTION_ARGS);

PG_FUNCTION_INFO_V1(dna_in);
PG_FUNCTION_INFO_V1(dna_out);
PG_FUNCTION_INFO_V1(dna_recv);
PG_FUNCTION_INFO_V1(dna_send);
PG_FUNCTION_INFO_V1(dna_constructor);
PG_FUNCTION_INFO_V1(dna_region);
PG_FUNCTION_INFO_V1(dna_length);
PG_FUNCTION_INFO_V1(dna_substr);

/* Return the number of sequence letters stored in a DNA value. */
static int32
dna_sequence_length(const Dna *dna)
{
    return VARSIZE(dna) - offsetof(Dna, letters);
}

/*
 * Get the logical sequence length without detoasting the DNA payload.
 *
 * toast_raw_datum_size() returns the original datum size, including
 * the varlena header, even when the datum is stored out-of-line.
 */
static int32
dna_raw_sequence_length(Datum datum)
{
    Size raw_size = toast_raw_datum_size(datum);
    Size metadata_size = offsetof(Dna, letters);

    if (raw_size < metadata_size ||
        raw_size - metadata_size > INT32_MAX)
    {
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid DNA datum size")));
    }

    return (int32) (raw_size - metadata_size);
}

/* Validate and uppercase a DNA sequence in place. */
static void
dna_validate_letters(char *letters, int32 len)
{
    int32 i;

    for (i = 0; i < len; i++)
    {
        char c = (char) toupper((unsigned char) letters[i]);

        if (c != 'A' && c != 'C' && c != 'G' &&
            c != 'T' && c != 'N')
        {
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                     errmsg("invalid DNA letter: \"%c\"", letters[i]),
                     errdetail("DNA sequences may contain only A, C, G, T, and N.")));
        }

        letters[i] = c;
    }
}

/* Construct a DNA value from region metadata and sequence letters. */
static Dna *
dna_make(int32 chrom, int32 start, int32 end,
         const char *letters, int32 len)
{
    Size total_size;
    Dna *result;
    int64 expected_length;

    if (chrom <= 0 || start <= 0 || end < start)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("invalid genomic region for DNA sequence")));
    }

    expected_length = (int64) end - (int64) start + 1;

    if (expected_length != len)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("DNA sequence length does not match genomic region"),
                 errdetail("Region length is " INT64_FORMAT
                           " but sequence length is %d.",
                           expected_length, len)));
    }

    total_size = offsetof(Dna, letters) + len;
    result = (Dna *) palloc(total_size);

    SET_VARSIZE(result, total_size);

    result->chrom = chrom;
    result->start = start;
    result->end = end;

    memcpy(result->letters, letters, len);
    dna_validate_letters(result->letters, len);

    return result;
}

/*
 * Input format:
 *     chromosome:start-end SEQUENCE
 *
 * Example:
 *     2:1001-1007 GATTACA
 */
Datum
dna_in(PG_FUNCTION_ARGS)
{
    char *input = PG_GETARG_CSTRING(0);
    char *region_text;
    char *letters;
    char *separator;
    char *sequence_end;
    int32 len;
    Datum region_datum;
    GenomicRegion *region;
    Dna *result;

    region_text = pstrdup(input);

    /* Skip leading whitespace. */
    while (*region_text && isspace((unsigned char) *region_text))
        region_text++;

    /* Find the whitespace separating the region and sequence. */
    separator = region_text;

    while (*separator && !isspace((unsigned char) *separator))
        separator++;

    if (*separator == '\0')
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("invalid input syntax for dna"),
                 errdetail("Expected format: chromosome:start-end SEQUENCE.")));
    }

    *separator = '\0';
    letters = separator + 1;

    /* Skip whitespace before the sequence. */
    while (*letters && isspace((unsigned char) *letters))
        letters++;

    /* Remove trailing whitespace. */
    sequence_end = letters + strlen(letters);

    while (sequence_end > letters &&
           isspace((unsigned char) sequence_end[-1]))
        sequence_end--;

    *sequence_end = '\0';

    len = (int32) strlen(letters);

    if (len == 0)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("DNA sequence cannot be empty")));
    }

    /* Use the existing genomic_region input function for parsing. */
    region_datum = DirectFunctionCall1(
        genomic_region_in,
        CStringGetDatum(region_text));

    region = (GenomicRegion *) DatumGetPointer(region_datum);

    result = dna_make(region->chrom, region->start, region->end,
                      letters, len);

    PG_RETURN_POINTER(result);
}

/* Convert a DNA value to its canonical text representation. */
Datum
dna_out(PG_FUNCTION_ARGS)
{
    Dna *dna = (Dna *) PG_GETARG_VARLENA_P(0);
    int32 len = dna_sequence_length(dna);
    char *result;

    result = psprintf("%d:%d-%d %.*s",
                      dna->chrom,
                      dna->start,
                      dna->end,
                      len,
                      dna->letters);

    PG_FREE_IF_COPY(dna, 0);

    PG_RETURN_CSTRING(result);
}

/*
 * Binary receive format:
 *     int32 chromosome
 *     int32 start
 *     int32 end
 *     remaining bytes: sequence letters
 */
Datum
dna_recv(PG_FUNCTION_ARGS)
{
    StringInfo buf = (StringInfo) PG_GETARG_POINTER(0);
    int32 chrom;
    int32 start;
    int32 end;
    int32 len;
    char *letters;
    Dna *result;

    chrom = pq_getmsgint(buf, 4);
    start = pq_getmsgint(buf, 4);
    end = pq_getmsgint(buf, 4);

    len = buf->len - buf->cursor;

    if (len <= 0)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("empty DNA sequence in binary input")));
    }

    letters = (char *) palloc(len);
    pq_copymsgbytes(buf, letters, len);
    pq_getmsgend(buf);

    result = dna_make(chrom, start, end, letters, len);

    PG_RETURN_POINTER(result);
}

/* Convert a DNA value to binary representation. */
Datum
dna_send(PG_FUNCTION_ARGS)
{
    Dna *dna = (Dna *) PG_GETARG_VARLENA_P(0);
    int32 len = dna_sequence_length(dna);
    StringInfoData buf;

    pq_begintypsend(&buf);

    pq_sendint32(&buf, dna->chrom);
    pq_sendint32(&buf, dna->start);
    pq_sendint32(&buf, dna->end);
    pq_sendbytes(&buf, dna->letters, len);

    PG_FREE_IF_COPY(dna, 0);

    PG_RETURN_BYTEA_P(pq_endtypsend(&buf));
}

/* SQL constructor: dna(region, letters). */
Datum
dna_constructor(PG_FUNCTION_ARGS)
{
    GenomicRegion *region =
        (GenomicRegion *) PG_GETARG_POINTER(0);
    text *sequence_text = PG_GETARG_TEXT_PP(1);
    int32 len = VARSIZE_ANY_EXHDR(sequence_text);
    char *letters = VARDATA_ANY(sequence_text);
    Dna *result;

    result = dna_make(region->chrom, region->start, region->end,
                      letters, len);

    PG_RETURN_POINTER(result);
}

/* Return the genomic region associated with a DNA value. */
Datum
dna_region(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    Dna *header;
    Datum result;

    /* Fetch only the varlena header and genomic metadata. */
    header = (Dna *) PG_DETOAST_DATUM_SLICE(
        datum, 0, offsetof(Dna, letters));

    result = DirectFunctionCall3(
        genomic_region_constructor,
        Int32GetDatum(header->chrom),
        Int32GetDatum(header->start),
        Int32GetDatum(header->end));

    pfree(header);

    return result;
}

/*
 * Return the sequence length directly from the varlena size.
 * No conversion to text or sequence copying is necessary.
 */
Datum
dna_length(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    int32 len = dna_raw_sequence_length(datum);

    PG_RETURN_INT32(len);
}

/*
 * Return the DNA sequence corresponding to a requested genomic region.
 * The requested region must be fully contained in the DNA value.
 */
Datum
dna_substr(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    GenomicRegion *requested =
        (GenomicRegion *) PG_GETARG_POINTER(1);

    Dna *header;
    struct varlena *sequence_slice;
    int32 sequence_length;
    int64 offset;
    int64 requested_length;
    Dna *result;

    /*
     * Read only the metadata first. The complete sequence is not
     * fetched just to validate the requested genomic coordinates.
     */
    header = (Dna *) PG_DETOAST_DATUM_SLICE(
        datum, 0, offsetof(Dna, letters));

    sequence_length = dna_raw_sequence_length(datum);

    if (requested->chrom != header->chrom ||
        requested->start < header->start ||
        requested->end > header->end ||
        requested->start > requested->end)
    {
        pfree(header);

        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested region is not contained in DNA sequence")));
    }

    offset = (int64) requested->start - (int64) header->start;
    requested_length =
        (int64) requested->end - (int64) requested->start + 1;

    if (offset < 0 ||
        requested_length <= 0 ||
        offset + requested_length > sequence_length ||
        (int64) offsetof(Dna, letters) + offset > INT32_MAX ||
        requested_length > INT32_MAX)
    {
        pfree(header);

        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid DNA substring boundaries")));
    }

    /*
     * Fetch only the requested letters from the DNA payload.
     * With STORAGE = external, PostgreSQL can retrieve this slice
     * without decompressing the complete sequence.
     */
    sequence_slice = PG_DETOAST_DATUM_SLICE(
        datum,
        (int32) (offsetof(Dna, letters) - VARHDRSZ + offset),
        (int32) requested_length);

    result = dna_make(
        requested->chrom,
        requested->start,
        requested->end,
        VARDATA_ANY(sequence_slice),
        (int32) requested_length);

    pfree(sequence_slice);
    pfree(header);

    PG_RETURN_POINTER(result);
}
