#include "postgres.h"
#include "access/detoast.h"
#include "fmgr.h"
#include "libpq/pqformat.h"
#include "utils/builtins.h"
#include "utils/memutils.h"
#include "varatt.h"
#include "dna.h"
#include "genomic_region.h"

#include <ctype.h>
#include <limits.h>
#include <stddef.h>
#include <string.h>


/* Return the number of sequence letters stored in a DNA value */
static int32 dna_sequence_length(const Dna *dna)
{
    // Get the total size of the DNA value, good practice size instead of int 
    Size total_size = VARSIZE(dna); 
    Size metadata_size = offsetof(Dna, letters); 
    if (total_size < metadata_size || total_size - metadata_size > INT32_MAX)
    {
        ereport(ERROR,(errcode(ERRCODE_DATA_CORRUPTED),errmsg("invalid DNA datum size")));
    }
    return (int32) (total_size - metadata_size);
}


static int32 dna_raw_sequence_length(Datum datum)
{
    //total size of object, get the raw size of the datum including v_len header
    Size raw_size = toast_raw_datum_size(datum);
    //size of object before letters, uses blueprint of DNA struct 
    Size metadata_size = offsetof(Dna, letters);
    //safeguard checks 
    if (raw_size < metadata_size || raw_size - metadata_size > INT32_MAX)
    {
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid DNA datum size")));
    }
    //return length of letters without detoasting 
    return (int32) (raw_size - metadata_size);
}

/* Fetch and validate the fixed-size metadata prefix of a DNA value. */
static Dna * dna_metadata_slice(Datum datum)
{
    Size metadata_size = offsetof(Dna, letters) - VARHDRSZ;
    Dna *header;
    header = (Dna *) PG_DETOAST_DATUM_SLICE(datum, 0, (int32) metadata_size);
    if ((Size) VARSIZE_ANY_EXHDR(header) != metadata_size)
    {
        pfree(header);
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("unexpected DNA metadata size")));
    }
    return header;
}

//Uppercase a DNA sequence in place and ensure that it contains the allowed letters
static void dna_validate_letters(char *letters, int32 len)
{
    int32 i;
    for (i = 0; i < len; i++)
    {
        char c = (char) toupper((unsigned char) letters[i]);
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N')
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
static Dna * dna_make(int32 chrom, int32 start, int32 end,const char *letters, int32 len)
{
    Size total_size;
    Dna *result;
    int64 expected_length;

    //ensure chromosome, start, end number is positive, otherwise invalid
    if (chrom <= 0)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("chromosome number must be positive"),
                errdetail("Received chromosome number %d.", chrom)));
    }

    if (start <= 0)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("start coordinate must be positive"),
                errdetail("Received start coordinate %d.", start)));
    }
    //ensure end is greater than start, otherwise invalid
    if (end < start)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                errmsg("end coordinate must be at least the start coordinate"),
                errdetail("Received start %d and end %d.", start, end)));
    }
    //given that there are inclusive ends, add one to the length
    expected_length = (int64) end - (int64) start + 1;
    //ensure the expected length matches the length of the sequence, otherwise invalid
    if (expected_length != len)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("DNA sequence length does not match genomic region"),
                 errdetail("Region length is " INT64_FORMAT
                           " but sequence length is %d.",
                           expected_length, len)));
    }
    //constant size plus the length of the sequence
    total_size = offsetof(Dna, letters) + len;

    //macro utilized to check if size meets ordinary memory allocation limits
    if (!AllocSizeIsValid(total_size))
    {
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("DNA sequence is too large")));
    }

    //1. allocate memory for the DNA value
    result = (Dna *) palloc(total_size);
    //2. set the var_len header to the total size
    SET_VARSIZE(result, total_size);
    result->chrom = chrom;
    result->start = start;
    result->end = end;
    // 3. copy the sequence letters to the DNA value, using f(x) that does not rely on /0 termination
    memcpy(result->letters, letters, len);
    dna_validate_letters(result->letters, len);
    return result;
}

//Functions used by PG directly 
/*Input format:chromosome:start-end SEQUENCE: */

PG_FUNCTION_INFO_V1(dna_in);
Datum dna_in(PG_FUNCTION_ARGS)
{
    //2:1001-1007 GATTACA - raw user text, casted void * to char*
    char *input = PG_GETARG_CSTRING(0);
    const char *region_start;
    const char *separator;
    const char *letters;
    const char *sequence_end;
    char *region_text;
    int32 len;
    Datum region_datum;
    GenomicRegion *region;
    Dna *result;
    region_start = input;
    // Skip leading whitespace. 
    while (*region_start && isspace((unsigned char) *region_start))
        region_start++;
    // Find the whitespace separating the region and sequence.
    separator = region_start;

    while (*separator && !isspace((unsigned char) *separator))
        separator++;

    if (*separator == '\0')
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("invalid input syntax for dna"),
                 errdetail("Expected format: chromosome:start-end SEQUENCE.")));
    }

    region_text = pnstrdup(region_start, separator - region_start);
    letters = separator + 1;

    /* Skip whitespace before the sequence. */
    while (*letters && isspace((unsigned char) *letters))
        letters++;

    /* Remove trailing whitespace. */
    sequence_end = letters + strlen(letters);

    while (sequence_end > letters &&
           isspace((unsigned char) sequence_end[-1]))
        sequence_end--;

    len = (int32) (sequence_end - letters);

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

    region = DatumGetGenomicRegionP(region_datum);

    result = dna_make(region->chrom, region->start, region->end,
                      letters, len);

    pfree(region);
    pfree(region_text);

    PG_RETURN_DNA_P(result);
}

/* Convert a DNA value to its canonical text representation. */
PG_FUNCTION_INFO_V1(dna_out);
Datum dna_out(PG_FUNCTION_ARGS)
{
    Dna *dna = PG_GETARG_DNA_P(0);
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
PG_FUNCTION_INFO_V1(dna_recv);
Datum dna_recv(PG_FUNCTION_ARGS)
{
    StringInfo buf = (StringInfo) PG_GETARG_POINTER(0);
    int32 chrom;
    int32 start;
    int32 end;
    int32 len;
    const char *letters;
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

    letters = pq_getmsgbytes(buf, len);
    pq_getmsgend(buf);

    result = dna_make(chrom, start, end, letters, len);

    PG_RETURN_DNA_P(result);
}

/* Convert a DNA value to binary representation. */
PG_FUNCTION_INFO_V1(dna_send);
Datum dna_send(PG_FUNCTION_ARGS)
{
    Dna *dna = PG_GETARG_DNA_P(0);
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
PG_FUNCTION_INFO_V1(dna_constructor);
Datum dna_constructor(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    text *sequence_text = PG_GETARG_TEXT_PP(1);
    int32 len = VARSIZE_ANY_EXHDR(sequence_text);
    char *letters = VARDATA_ANY(sequence_text);
    Dna *result;

    result = dna_make(region->chrom, region->start, region->end,
                      letters, len);

    PG_FREE_IF_COPY(sequence_text, 1);

    PG_RETURN_DNA_P(result);
}

/* Return the genomic region associated with a DNA value. */
PG_FUNCTION_INFO_V1(dna_region);
Datum dna_region(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    Dna *header;
    Datum result;

    header = dna_metadata_slice(datum);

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
PG_FUNCTION_INFO_V1(dna_length);
Datum dna_length(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    int32 len = dna_raw_sequence_length(datum);

    PG_RETURN_INT32(len);
}

/*
 * Return the DNA sequence corresponding to a requested genomic region.
 * The requested region must be fully contained in the DNA value.
 */

PG_FUNCTION_INFO_V1(dna_substr);
Datum dna_substr(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    GenomicRegion *requested = PG_GETARG_GENOMIC_REGION_P(1);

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
    header = dna_metadata_slice(datum);

    sequence_length = dna_raw_sequence_length(datum);

    if (requested->chrom != header->chrom)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested chromosome does not match DNA chromosome"),
                 errdetail("Requested chromosome is %d, but DNA chromosome is %d.",
                           requested->chrom, header->chrom)));
    }

    if (requested->start > requested->end)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested region start exceeds its end"),
                 errdetail("Requested start is %d, but requested end is %d.",
                           requested->start, requested->end)));
    }

    if (requested->start < header->start)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested region starts before DNA sequence"),
                 errdetail("Requested start is %d, but DNA starts at %d.",
                           requested->start, header->start)));
    }

    if (requested->end > header->end)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested region ends after DNA sequence"),
                 errdetail("Requested end is %d, but DNA ends at %d.",
                           requested->end, header->end)));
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

    if ((int64) VARSIZE_ANY_EXHDR(sequence_slice) != requested_length)
    {
        pfree(sequence_slice);
        pfree(header);

        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("unexpected DNA substring size")));
    }

    result = dna_make(
        requested->chrom,
        requested->start,
        requested->end,
        VARDATA_ANY(sequence_slice),
        (int32) requested_length);

    pfree(sequence_slice);
    pfree(header);

    PG_RETURN_DNA_P(result);
}
