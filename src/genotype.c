#include "postgres.h"
#include "access/detoast.h"
#include "varatt.h"
#include "utils/memutils.h"
#include "fmgr.h"
#include "libpq/pqformat.h"
#include "utils/builtins.h"
#include "utils/array.h"
#include "catalog/pg_type_d.h"
#include "access/gin.h"
#include "access/stratnum.h"
#include "dna.h"
#include "genomic_region.h"
#include "genotype.h"

#include <ctype.h>
#include <limits.h>
#include <stddef.h>
#include <string.h>

PG_FUNCTION_INFO_V1(genotype_in);
PG_FUNCTION_INFO_V1(genotype_from_dna);
PG_FUNCTION_INFO_V1(genotype_out);
PG_FUNCTION_INFO_V1(genotype_recv);
PG_FUNCTION_INFO_V1(genotype_send);
PG_FUNCTION_INFO_V1(genotype_region);
PG_FUNCTION_INFO_V1(genotype_length);
PG_FUNCTION_INFO_V1(genotype_get);
PG_FUNCTION_INFO_V1(genotype_substr);
PG_FUNCTION_INFO_V1(genotype_counts);
PG_FUNCTION_INFO_V1(genotype_contains);
PG_FUNCTION_INFO_V1(genotype_gin_extract_value);
PG_FUNCTION_INFO_V1(genotype_gin_extract_query);
PG_FUNCTION_INFO_V1(genotype_gin_consistent);

// Convert a genotype character into its internal value.
static int32 genotype_decode(char c)
{
    switch (c)
    {
        case '0':
            return 0;
        case '1':
            return 1;
        case '2':
            return 2;
        case '?':
            return 3;
        default:
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                     errmsg("invalid genotype character: \"%c\"", c),
                     errdetail("Genotypes may contain only 0, 1, 2, and ?.")));
    }
    //silences compiler warnings 
    pg_unreachable();
}

// Convert internal value into its char representation.
static char genotype_encode(int32 value)
{
    switch (value)
    {
        case 0:
            return '0';
        case 1:
            return '1';
        case 2:
            return '2';
        case 3:
            return '?';
        default:
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid internal genotype value")));
    }
    pg_unreachable();
}

//Ensure valid values for genomic region, return expected length of genotype
//from the values of the genomic region, calculate the expected length of the genotype
static int64 genotype_region_length(int32 chrom, int32 start, int32 end)
{
    int64 length;
    if (chrom < 1 || start < 1 || end < start)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("invalid genomic region for genotype")));
    //same logic as for dna region length
    length = (int64) end - (int64) start + 1;
    //guardrail added to prevent overflow
    if (length > INT_MAX)
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("genotype region is too large")));
    return length;
}

//returns length of the genotype from genotype struct and checks that it matches expected size.
static int64 genotype_validate_metadata(const Genotype *genotype, Size total_size)
{
    Size expected_size;
    
    //guardrail, total size should be at least the size up to the runs array
    if (total_size < offsetof(Genotype, runs))
        ereport(ERROR,(errcode(ERRCODE_DATA_CORRUPTED), errmsg("invalid genotype datum header")));
    //guardrail, ensure valid values for genomic region
    if (genotype->chrom <= 0 ||genotype->start <= 0 ||genotype->end < genotype->start ||genotype->nruns <= 0)
        ereport(ERROR,(errcode(ERRCODE_DATA_CORRUPTED),errmsg("invalid genotype metadata")));
    //guardrail, ensure valid number of runs
    if ((Size) genotype->nruns >
        (MaxAllocSize - offsetof(Genotype, runs)) /
        sizeof(GenotypeRun))
        ereport(ERROR,(errcode(ERRCODE_DATA_CORRUPTED),errmsg("invalid genotype run count")));

     //expected size of the genotype, including the runs array   
    expected_size = offsetof(Genotype, runs) + (Size) genotype->nruns * sizeof(GenotypeRun);

    if (total_size != expected_size)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("incorrect genotype datum size")));

   
    return (int64) genotype->end - genotype->start + 1;
}

//check all values of genotype inclduing runs array
void genotype_validate(const Genotype *genotype)
{
    int64 expected_length;
    int64 total_length = 0;
    int32 i;
    //get size and ensure valid values for eveyrthing except runs array
    expected_length = genotype_validate_metadata(genotype, (Size) VARSIZE(genotype));
    //checking runs array
    for (i = 0; i < genotype->nruns; i++)
    {
        //ensure that value is 0,1,3 and that length makes sense 
        const GenotypeRun *run = &genotype->runs[i];
        if (run->length <= 0 || run->value < 0 || run->value > 3)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid genotype run")));
        //ensure that runs are not adjacent and have different values. Efficiency check
        if (i > 0 && run->value == genotype->runs[i - 1].value)
            ereport(ERROR,(errcode(ERRCODE_DATA_CORRUPTED),errmsg("non-canonical genotype: adjacent runs have equal values")));

        total_length += run->length;
    }
    //guardrail, ensure that total length does not exceed expected length
    if (total_length != expected_length)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("genotype runs do not cover the genomic region")));
}

//get metadata slice of genotype and validate it
static Genotype * genotype_metadata_slice(Datum datum)
{
    //metadata minus varlena header
    Size metadata_size = offsetof(Genotype, runs) - VARHDRSZ;
    Genotype *header;
    //detoast only the header
    header = (Genotype *) PG_DETOAST_DATUM_SLICE(datum, 0, (int32) metadata_size);
    //guardrail, ensure that the size of the header is the same as the metadata size
    if ((Size) VARSIZE_ANY_EXHDR(header) != metadata_size)
    {
        pfree(header);
        ereport(ERROR,(errcode(ERRCODE_DATA_CORRUPTED),errmsg("unexpected genotype metadata size")));
    }
    //validate the metadata
    genotype_validate_metadata(header, toast_raw_datum_size(datum));

    return header;
}

//Construct a genotype from a sequence
static Genotype * genotype_make(int32 chrom, int32 start, int32 end, const char *sequence, int32 sequence_length)
{
    int64 expected_length;
    int32 nruns = 0;
    int32 i;
    Size total_size;
    Genotype *result;

    expected_length = genotype_region_length(chrom, start, end);

    if (sequence_length <= 0 ||expected_length != sequence_length)
        ereport(ERROR,(errcode(ERRCODE_INVALID_PARAMETER_VALUE),errmsg("genotype length does not match genomic region"),
                errdetail("Region length is " INT64_FORMAT
                           " but genotype length is %d.",
                           expected_length, sequence_length)));

    // check that values in sequence are valid, count nruns to pass correct size to palloc
    for (i = 0; i < sequence_length; i++)
    {
        int32 value = genotype_decode(sequence[i]);
        if (i == 0 || value != genotype_decode(sequence[i - 1]))//current val diff from previous = new run
            nruns++;
    }

    //guardrail, ensure that nruns does not exceed the max allowed
    if ((Size) nruns >
        (MaxAllocSize - offsetof(Genotype, runs)) / sizeof(GenotypeRun))
        ereport(ERROR,(errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED), errmsg("genotype value is too large")));

    total_size = offsetof(Genotype, runs) +(Size) nruns * sizeof(GenotypeRun);

    result = (Genotype *) palloc0(total_size);//palloc0 initializes the memory 
    SET_VARSIZE(result, total_size);

    result->chrom = chrom;
    result->start = start;
    result->end = end;
    result->nruns = nruns;

    //reset nruns, Second pass: populate the RLE representation. 
    nruns = -1;

    for (i = 0; i < sequence_length; i++)
    {
        int32 value = genotype_decode(sequence[i]);
        //if first run (represents one nrun) or change of nrun by old_val != new_val, update array 
        if (i == 0 ||value != genotype_decode(sequence[i - 1]))
        {
            nruns++;
            //add valuees to varlena array of type GenotypeRun
            result->runs[nruns].length = 1;
            result->runs[nruns].value = value;
        }
        else
        {   //if same run, increment length
            result->runs[nruns].length++;
        }
    }

    return result;
}

/*
 * Construct a genotype directly from binary run data.
 * This validates that the runs form a canonical representation:
 * positive lengths, valid values, no adjacent equal runs, and
 * a total length matching the genomic region.
 */
static Genotype * genotype_make_runs(int32 chrom, int32 start, int32 end, int32 nruns, const GenotypeRun *runs)
{
    int64 expected_length;
    int64 total_length = 0;
    Size total_size;
    Genotype *result;
    int32 i;

    expected_length = genotype_region_length(chrom, start, end);

    if (nruns <= 0)
        ereport(ERROR,(errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),errmsg("genotype must contain at least one run")));
    //guardrail, ensure that nruns does not exceed the max allowed
    if ((Size) nruns >(MaxAllocSize - offsetof(Genotype, runs)) / sizeof(GenotypeRun))
        ereport(ERROR,(errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),errmsg("genotype value is too large")));

    //check that runs are valid and do not exceed expected length
    for (i = 0; i < nruns; i++)
    {
        if (runs[i].length <= 0 ||runs[i].value < 0 || runs[i].value > 3)
            ereport(ERROR,(errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),errmsg("invalid genotype run")));
        if (i > 0 && runs[i].value == runs[i - 1].value)
            ereport(ERROR,(errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),errmsg("adjacent genotype runs must have different values")));

        total_length += runs[i].length;
        if (total_length > expected_length)
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                     errmsg("genotype runs exceed genomic region length")));
    }

    if (total_length != expected_length)
        ereport(ERROR,(errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),errmsg("genotype runs do not cover the genomic region")));

    //get the size of the genotype, including the runs array
    total_size = offsetof(Genotype, runs) +(Size) nruns * sizeof(GenotypeRun);

    result = (Genotype *) palloc(total_size);
    SET_VARSIZE(result, total_size);

    result->chrom = chrom;
    result->start = start;
    result->end = end;
    result->nruns = nruns;
    //copy the runs array to the genotype struct in varlena array result->runs
    memcpy(result->runs, runs,(Size) nruns * sizeof(GenotypeRun));

    return result;
}

/*
 * Text input format:
 *     chromosome:start-end GENOTYPE
 * Example:
 *     1:1-10 00100001?0
 */
Datum genotype_in(PG_FUNCTION_ARGS)
{
    char *input = PG_GETARG_CSTRING(0);
    char *copy = pstrdup(input);
    char *region_text;
    char *separator;
    char *sequence;
    char *sequence_end;
    Datum region_datum;
    GenomicRegion *region;
    Genotype *result;
    int32 sequence_length;

    region_text = copy;

    while (*region_text && isspace((unsigned char) *region_text))
        region_text++;

    separator = region_text;

    while (*separator && !isspace((unsigned char) *separator))
        separator++;

    if (*separator == '\0')
        ereport(ERROR,(errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("invalid input syntax for genotype"),
                 errdetail("Expected format: chromosome:start-end GENOTYPE.")));

    *separator = '\0';
    sequence = separator + 1;

    while (*sequence && isspace((unsigned char) *sequence))
        sequence++;

    sequence_end = sequence + strlen(sequence);

    while (sequence_end > sequence &&
           isspace((unsigned char) sequence_end[-1]))
        sequence_end--;

    *sequence_end = '\0';

    sequence_length = (int32) strlen(sequence);

    if (sequence_length <= 0)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("genotype sequence cannot be empty")));

    region_datum = DirectFunctionCall1(genomic_region_in,CStringGetDatum(region_text));

    region = (GenomicRegion *) DatumGetPointer(region_datum);

    result = genotype_make(
        region->chrom,
        region->start,
        region->end,
        sequence,
        sequence_length);

    pfree(region);
    pfree(copy);

    PG_RETURN_POINTER(result);
}

/* Convert an RLE genotype to its canonical text representation. */
Datum genotype_out(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    int64 sequence_length;
    Size output_size;
    char *output;
    char *cursor;
    int32 i;

    genotype_validate(genotype);

    sequence_length =
        (int64) genotype->end - genotype->start + 1;

    if ((Size) sequence_length > MaxAllocSize - 64)
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("genotype text representation is too large")));

    output_size = (Size) sequence_length + 64;
    output = (char *) palloc(output_size);
    cursor = output;

    cursor += sprintf(cursor, "%d:%d-%d ",
                      genotype->chrom,
                      genotype->start,
                      genotype->end);

    for (i = 0; i < genotype->nruns; i++)
    {
        int32 j;
        char value = genotype_encode(genotype->runs[i].value);

        for (j = 0; j < genotype->runs[i].length; j++)
            *cursor++ = value;
    }

    *cursor = '\0';

    PG_FREE_IF_COPY(genotype, 0);

    PG_RETURN_CSTRING(output);
}

/*
 * Binary receive format:
 *
 *     int32 chromosome
 *     int32 start
 *     int32 end
 *     int32 number_of_runs
 *     repeated:
 *         int32 run_length
 *         int32 run_value
 */
Datum genotype_recv(PG_FUNCTION_ARGS)
{
    StringInfo buffer = (StringInfo) PG_GETARG_POINTER(0);
    int32 chrom;
    int32 start;
    int32 end;
    int32 nruns;
    GenotypeRun *runs;
    Genotype *result;
    int32 i;

    if (buffer->len - buffer->cursor < 16)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("incomplete binary genotype header")));

    chrom = (int32) pq_getmsgint(buffer, 4);
    start = (int32) pq_getmsgint(buffer, 4);
    end = (int32) pq_getmsgint(buffer, 4);
    nruns = (int32) pq_getmsgint(buffer, 4);

    if (nruns <= 0 ||
        (Size) nruns >
        (MaxAllocSize - offsetof(Genotype, runs)) / sizeof(GenotypeRun))
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("invalid number of genotype runs")));

    if ((int64) (buffer->len - buffer->cursor) !=
        (int64) nruns * 8)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("incorrect binary genotype payload length")));

    runs = (GenotypeRun *) palloc(
        (Size) nruns * sizeof(GenotypeRun));

    for (i = 0; i < nruns; i++)
    {
        runs[i].length = (int32) pq_getmsgint(buffer, 4);
        runs[i].value = (int32) pq_getmsgint(buffer, 4);
    }

    pq_getmsgend(buffer);

    result = genotype_make_runs(
        chrom, start, end, nruns, runs);

    pfree(runs);

    PG_RETURN_POINTER(result);
}

/* Convert an RLE genotype into its binary representation. */
Datum genotype_send(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    StringInfoData buffer;
    int32 i;

    genotype_validate(genotype);

    pq_begintypsend(&buffer);

    pq_sendint32(&buffer, genotype->chrom);
    pq_sendint32(&buffer, genotype->start);
    pq_sendint32(&buffer, genotype->end);
    pq_sendint32(&buffer, genotype->nruns);

    for (i = 0; i < genotype->nruns; i++)
    {
        pq_sendint32(&buffer, genotype->runs[i].length);
        pq_sendint32(&buffer, genotype->runs[i].value);
    }

    PG_FREE_IF_COPY(genotype, 0);

    PG_RETURN_BYTEA_P(pq_endtypsend(&buffer));
}

/*
 * Return the genomic region covered by a genotype.
 *
 * The existing genomic_region input function is reused to construct
 * the result, avoiding duplication of its internal representation.
 */
Datum genotype_region(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    Genotype *header;
    Datum result;

    header = genotype_metadata_slice(datum);

    result = DirectFunctionCall3(
        genomic_region_constructor,
        Int32GetDatum(header->chrom),
        Int32GetDatum(header->start),
        Int32GetDatum(header->end));

    pfree(header);

    PG_RETURN_DATUM(result);
}

/*
 * Return the number of genomic positions covered by a genotype.
 *
 * This reads only the genomic coordinates from the genotype header.
 * It does not expand or inspect the RLE runs.
 */
Datum genotype_length(PG_FUNCTION_ARGS)
{
    Datum datum = PG_GETARG_DATUM(0);
    Genotype *header = genotype_metadata_slice(datum);
    int64 result;

    result = genotype_region_length(
        header->chrom,
        header->start,
        header->end);

    pfree(header);

    PG_RETURN_INT32((int32) result);
}

/*
 * Return the genotype value at an absolute genomic position.
 *
 * The RLE runs are traversed directly. The full genotype sequence
 * is never expanded.
 *
 * Values:
 *     0, 1, 2 -> returned as smallint
 *     3       -> returned as SQL NULL (unknown genotype)
 */
Datum genotype_get(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    int32 position = PG_GETARG_INT32(1);
    int64 offset;
    int64 cumulative = 0;
    int32 i;

    genotype_validate(genotype);

    if (position < genotype->start || position > genotype->end)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("position %d is outside genotype region %d:%d-%d",
                        position,
                        genotype->chrom,
                        genotype->start,
                        genotype->end)));

    offset = (int64) position - genotype->start;

    for (i = 0; i < genotype->nruns; i++)
    {
        cumulative += genotype->runs[i].length;

        if (offset < cumulative)
        {
            int32 value = genotype->runs[i].value;

            PG_FREE_IF_COPY(genotype, 0);

            if (value == 3)
                PG_RETURN_NULL();

            PG_RETURN_INT16((int16) value);
        }
    }

    ereport(ERROR,
            (errcode(ERRCODE_DATA_CORRUPTED),
             errmsg("genotype runs do not cover the requested position")));

    PG_RETURN_NULL();
}

/*
 * Extract a genomic subregion without expanding the RLE sequence.
 */
Datum genotype_substr(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    GenomicRegion *requested =
        (GenomicRegion *) PG_GETARG_POINTER(1);

    int64 slice_start;
    int64 slice_end;
    int64 run_start = 0;
    int32 count = 0;
    int32 i;
    GenotypeRun *slice_runs;
    Genotype *result;

    genotype_validate(genotype);

    if (requested->chrom != genotype->chrom ||
        requested->start < genotype->start ||
        requested->end > genotype->end ||
        requested->end < requested->start)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested region is outside genotype region")));

    slice_start = (int64) requested->start - genotype->start;
    slice_end = (int64) requested->end - genotype->start;

    slice_runs = (GenotypeRun *) palloc(
        (Size) genotype->nruns * sizeof(GenotypeRun));

    for (i = 0; i < genotype->nruns; i++)
    {
        int64 run_end = run_start + genotype->runs[i].length - 1;
        int64 overlap_start = run_start > slice_start
                                  ? run_start : slice_start;
        int64 overlap_end = run_end < slice_end
                                ? run_end : slice_end;

        if (overlap_start <= overlap_end)
        {
            slice_runs[count].length =
                (int32) (overlap_end - overlap_start + 1);
            slice_runs[count].value = genotype->runs[i].value;
            count++;
        }

        run_start = run_end + 1;

        if (run_start > slice_end)
            break;
    }

    result = genotype_make_runs(
        requested->chrom,
        requested->start,
        requested->end,
        count,
        slice_runs);

    pfree(slice_runs);
    PG_FREE_IF_COPY(genotype, 0);

    PG_RETURN_POINTER(result);
}

/*
 * Count occurrences of 0, 1, 2, and ? in an RLE genotype.
 *
 * The returned bigint array uses this order:
 *     [1] number of 0 values
 *     [2] number of 1 values
 *     [3] number of 2 values
 *     [4] number of unknown (?) values
 *
 * Counts are calculated directly from the RLE runs.
 */
Datum genotype_counts(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    int64 counts[4] = {0, 0, 0, 0};
    Datum values[4];
    ArrayType *result;
    int32 i;

    genotype_validate(genotype);

    for (i = 0; i < genotype->nruns; i++)
    {
        int32 value = genotype->runs[i].value;

        if (value < 0 || value > 3)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid internal genotype value")));

        counts[value] += genotype->runs[i].length;
    }

    for (i = 0; i < 4; i++)
        values[i] = Int64GetDatum(counts[i]);

    result = construct_array(
        values,
        4,
        INT8OID,
        sizeof(int64),
        true,
        TYPALIGN_DOUBLE);

    PG_FREE_IF_COPY(genotype, 0);

    PG_RETURN_ARRAYTYPE_P(result);
}

/*
 * Check whether a genotype contains a genotype pattern.
 *
 * The pattern must lie entirely inside the left-hand genotype
 * and must be on the same chromosome.
 *
 * Pattern values:
 *     0, 1, 2 -> exact match required
 *     3       -> wildcard (matches any value)
 *
 * A concrete pattern value never matches an unknown value in
 * the left-hand genotype.
 *
 * Both genotypes are traversed directly through their RLE runs.
 * Neither sequence is expanded.
 */
Datum genotype_contains(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    Genotype *pattern = (Genotype *) PG_GETARG_VARLENA_P(1);

    int32 genotype_run = 0;
    int32 pattern_run;
    int64 skip;
    int64 genotype_run_offset = 0;
    bool matches = true;

    genotype_validate(genotype);
    genotype_validate(pattern);

    /* The pattern must be on the same chromosome and contained. */
    if (pattern->chrom != genotype->chrom ||
        pattern->start < genotype->start ||
        pattern->end > genotype->end)
    {
        PG_FREE_IF_COPY(genotype, 0);
        PG_FREE_IF_COPY(pattern, 1);
        PG_RETURN_BOOL(false);
    }

    /* Find the RLE run containing the pattern's first position. */
    skip = (int64) pattern->start - genotype->start;

    while (genotype_run < genotype->nruns)
    {
        int32 run_length = genotype->runs[genotype_run].length;

        if (run_length <= 0)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid genotype run length")));

        if (skip < run_length)
        {
            genotype_run_offset = skip;
            break;
        }

        skip -= run_length;
        genotype_run++;
    }

    if (genotype_run >= genotype->nruns)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("genotype runs do not cover the pattern region")));

    /* Compare pattern runs against the corresponding genotype runs. */
    for (pattern_run = 0;
         pattern_run < pattern->nruns && matches;
         pattern_run++)
    {
        int32 pattern_value = pattern->runs[pattern_run].value;
        int64 pattern_remaining = pattern->runs[pattern_run].length;

        if (pattern_remaining <= 0 ||
            pattern_value < 0 || pattern_value > 3)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid pattern genotype run")));

        while (pattern_remaining > 0)
        {
            int32 genotype_value;
            int64 genotype_remaining;
            int64 compared_length;

            if (genotype_run >= genotype->nruns)
                ereport(ERROR,
                        (errcode(ERRCODE_DATA_CORRUPTED),
                         errmsg("genotype runs do not cover the pattern region")));

            genotype_value = genotype->runs[genotype_run].value;

            if (genotype_value < 0 || genotype_value > 3)
                ereport(ERROR,
                        (errcode(ERRCODE_DATA_CORRUPTED),
                         errmsg("invalid genotype run value")));

            genotype_remaining =
                (int64) genotype->runs[genotype_run].length -
                genotype_run_offset;

            if (genotype_remaining <= 0)
                ereport(ERROR,
                        (errcode(ERRCODE_DATA_CORRUPTED),
                         errmsg("invalid genotype run length")));

            compared_length =
                pattern_remaining < genotype_remaining
                    ? pattern_remaining
                    : genotype_remaining;

            /* Value 3 in the pattern represents a wildcard. */
            if (pattern_value != 3 &&
                genotype_value != pattern_value)
            {
                matches = false;
                break;
            }

            pattern_remaining -= compared_length;
            genotype_run_offset += compared_length;

            /* Advance when the current genotype run is exhausted. */
            if (genotype_run_offset ==
                genotype->runs[genotype_run].length)
            {
                genotype_run++;
                genotype_run_offset = 0;
            }
        }
    }

    PG_FREE_IF_COPY(genotype, 0);
    PG_FREE_IF_COPY(pattern, 1);

    PG_RETURN_BOOL(matches);
}

/*
 * Generate a compact hash key for a chromosome, genomic position,
 * and concrete genotype value.
 *
 * Hash collisions can produce extra GIN candidates, but cannot
 * produce false negatives. The exact containment operator rechecks
 * every candidate.
 */
static uint32 genotype_gin_key_hash(int32 chrom, int32 position, int32 value)
{
    uint32 hash = 2166136261U;

    hash = (hash ^ (uint32) chrom) * 16777619U;
    hash = (hash ^ (uint32) position) * 16777619U;
    hash = (hash ^ (uint32) value) * 16777619U;

    return hash;
}

/*
 * Extract index keys from a stored genotype.
 *
 * Only concrete alleles 1 and 2 are indexed.
 * Alleles 0 and ? are deliberately omitted.
 */
Datum genotype_gin_extract_value(PG_FUNCTION_ARGS)
{
    Genotype *genotype = (Genotype *) PG_GETARG_VARLENA_P(0);
    int32 *nkeys = (int32 *) PG_GETARG_POINTER(1);

    Datum *entries;
    int64 key_count = 0;
    int64 position;
    int32 i;
    int64 output_index = 0;

    genotype_validate(genotype);

    position = genotype->start;
    *nkeys = 0;

    for (i = 0; i < genotype->nruns; i++)
    {
        int32 run_length = genotype->runs[i].length;
        int32 value = genotype->runs[i].value;

        if (run_length <= 0 || value < 0 || value > 3)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid genotype run in GIN extraction")));

        if (value == 1 || value == 2)
            key_count += run_length;

        position += run_length;
    }

    if (position != (int64) genotype->end + 1)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("genotype runs do not cover the declared region")));

    if (key_count == 0)
    {
        PG_FREE_IF_COPY(genotype, 0);
        PG_RETURN_POINTER(NULL);
    }

    if (key_count > INT_MAX ||
        !AllocSizeIsValid((Size) key_count * sizeof(Datum)))
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("too many GIN keys for genotype")));

    entries = (Datum *) palloc((Size) key_count * sizeof(Datum));

    position = genotype->start;

    for (i = 0; i < genotype->nruns; i++)
    {
        int32 run_length = genotype->runs[i].length;
        int32 value = genotype->runs[i].value;
        int32 j;

        if (value == 1 || value == 2)
        {
            for (j = 0; j < run_length; j++)
            {
                uint32 hash = genotype_gin_key_hash(
                    genotype->chrom,
                    (int32) (position + j),
                    value
                );

                entries[output_index++] = Int32GetDatum((int32) hash);
            }
        }

        position += run_length;
    }

    *nkeys = (int32) output_index;

    PG_FREE_IF_COPY(genotype, 0);

    PG_RETURN_POINTER(entries);
}

/*
 * Extract query keys from the right-hand genotype pattern.
 *
 * Concrete 1 and 2 positions become required index keys.
 * Zeroes and wildcards are left to the exact recheck.
 *
 * If no concrete nonzero keys exist, every row must be considered.
 */
Datum genotype_gin_extract_query(PG_FUNCTION_ARGS)
{
    Genotype *pattern = (Genotype *) PG_GETARG_VARLENA_P(0);
    int32 *nkeys = (int32 *) PG_GETARG_POINTER(1);
    StrategyNumber strategy = PG_GETARG_UINT16(2);
    int32 i;
    int64 key_count = 0;
    int64 position;
    int64 output_index = 0;
    Datum *entries;

    bool **pmatch = (bool **) PG_GETARG_POINTER(3);
    Pointer **extra_data = (Pointer **) PG_GETARG_POINTER(4);
    bool **null_flags = (bool **) PG_GETARG_POINTER(5);
    int32 *search_mode = (int32 *) PG_GETARG_POINTER(6);

    genotype_validate(pattern);

    position = pattern->start;

    if (strategy != 1)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("unsupported genotype GIN strategy: %d",
                        (int) strategy)));

    *nkeys = 0;
    *search_mode = GIN_SEARCH_MODE_DEFAULT;

    if (pmatch != NULL)
        *pmatch = NULL;

    if (extra_data != NULL)
        *extra_data = NULL;

    if (null_flags != NULL)
        *null_flags = NULL;

    for (i = 0; i < pattern->nruns; i++)
    {
        int32 run_length = pattern->runs[i].length;
        int32 value = pattern->runs[i].value;

        if (run_length <= 0 || value < 0 || value > 3)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid genotype run in GIN query extraction")));

        if (value == 1 || value == 2)
            key_count += run_length;

        position += run_length;
    }

    if (position != (int64) pattern->end + 1)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("query genotype runs do not cover the declared region")));

    if (key_count == 0)
    {
        *search_mode = GIN_SEARCH_MODE_ALL;

        PG_FREE_IF_COPY(pattern, 0);

        PG_RETURN_POINTER(NULL);
    }

    if (key_count > INT_MAX ||
        !AllocSizeIsValid((Size) key_count * sizeof(Datum)))
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("too many GIN query keys for genotype")));

    entries = (Datum *) palloc((Size) key_count * sizeof(Datum));

    position = pattern->start;

    for (i = 0; i < pattern->nruns; i++)
    {
        int32 run_length = pattern->runs[i].length;
        int32 value = pattern->runs[i].value;
        int32 j;

        if (value == 1 || value == 2)
        {
            for (j = 0; j < run_length; j++)
            {
                uint32 hash = genotype_gin_key_hash(
                    pattern->chrom,
                    (int32) (position + j),
                    value
                );

                entries[output_index++] = Int32GetDatum((int32) hash);
            }
        }

        position += run_length;
    }

    *nkeys = (int32) output_index;

    PG_FREE_IF_COPY(pattern, 0);

    PG_RETURN_POINTER(entries);
}

/*
 * GIN consistency function.
 *
 * All extracted query keys must be present for an index candidate
 * to be accepted. The exact genotype @> operator must then recheck
 * the candidate because zeroes, wildcards, and hash collisions are
 * not fully represented by the index.
 */
Datum genotype_gin_consistent(PG_FUNCTION_ARGS)
{
    bool *check = (bool *) PG_GETARG_POINTER(0);
    StrategyNumber strategy = PG_GETARG_UINT16(1);
    int32 nkeys = PG_GETARG_INT32(3);
    bool *recheck = (bool *) PG_GETARG_POINTER(5);
    int32 i;

    if (strategy != 1)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("unsupported genotype GIN strategy: %d",
                        (int) strategy)));

    *recheck = true;

    for (i = 0; i < nkeys; i++)
    {
        if (!check[i])
            PG_RETURN_BOOL(false);
    }

    PG_RETURN_BOOL(true);
}


/*
 * Convert two DNA copies into a genotype relative to a reference.
 *
 * At each position:
 *   - If either copy contains N, the genotype is unknown (3 / '?').
 *   - Otherwise, count how many copies differ from the reference:
 *       0 = both copies match
 *       1 = exactly one copy differs
 *       2 = both copies differ
 *
 * All three DNA values must describe exactly the same genomic region.
 *
 * The output is constructed directly as RLE. The DNA inputs are
 * detoasted once, and no intermediate genotype text is created.
 */
Datum genotype_from_dna(PG_FUNCTION_ARGS)
{
    Dna *copy1 = PG_GETARG_DNA_P(0);
    Dna *copy2 = PG_GETARG_DNA_P(1);
    Dna *reference = PG_GETARG_DNA_P(2);

    int32 length1;
    int32 length2;
    int32 reference_length;
    int32 sequence_length;
    int32 nruns = 0;
    int32 i;
    int32 previous_value = -1;
    int32 run_index = -1;
    GenotypeRun *runs;
    Genotype *result;

    /* All inputs must describe exactly the same genomic region. */
    if (copy1->chrom != copy2->chrom ||
        copy1->chrom != reference->chrom ||
        copy1->start != copy2->start ||
        copy1->start != reference->start ||
        copy1->end != copy2->end ||
        copy1->end != reference->end)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("DNA inputs must cover exactly the same genomic region")));

    /*
     * The inputs have been detoasted by PG_GETARG_VARLENA_P,
     * so their sequence lengths can be read from their varlena sizes.
     */
    length1 = VARSIZE(copy1) - (int32) offsetof(Dna, letters);
    length2 = VARSIZE(copy2) - (int32) offsetof(Dna, letters);
    reference_length =
        VARSIZE(reference) - (int32) offsetof(Dna, letters);

    if (length1 <= 0 ||
        length1 != length2 ||
        length1 != reference_length)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("DNA sequence lengths do not match")));

    sequence_length = length1;

    if (genotype_region_length(copy1->chrom,
                               copy1->start,
                               copy1->end) != sequence_length)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("DNA sequence length does not match its genomic region")));

    /* First pass: count the number of RLE runs. */
    for (i = 0; i < sequence_length; i++)
    {
        char base1 = copy1->letters[i];
        char base2 = copy2->letters[i];
        char ref_base = reference->letters[i];
        int32 value;

        if (base1 == 'N' || base2 == 'N')
            value = 3;
        else
            value = (base1 != ref_base) + (base2 != ref_base);

        if (i == 0 || value != previous_value)
            nruns++;

        previous_value = value;
    }

    if ((Size) nruns >
        (MaxAllocSize / sizeof(GenotypeRun)))
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("genotype run data is too large")));

    runs = (GenotypeRun *) palloc(
        (Size) nruns * sizeof(GenotypeRun));

    /* Second pass: populate the RLE runs directly. */
    previous_value = -1;

    for (i = 0; i < sequence_length; i++)
    {
        char base1 = copy1->letters[i];
        char base2 = copy2->letters[i];
        char ref_base = reference->letters[i];
        int32 value;

        if (base1 == 'N' || base2 == 'N')
            value = 3;
        else
            value = (base1 != ref_base) + (base2 != ref_base);

        if (i == 0 || value != previous_value)
        {
            run_index++;
            runs[run_index].length = 1;
            runs[run_index].value = value;
        }
        else
        {
            runs[run_index].length++;
        }

        previous_value = value;
    }

    result = genotype_make_runs(
        copy1->chrom,
        copy1->start,
        copy1->end,
        nruns,
        runs);

    pfree(runs);

    PG_FREE_IF_COPY(copy1, 0);
    PG_FREE_IF_COPY(copy2, 1);
    PG_FREE_IF_COPY(reference, 2);
    PG_RETURN_POINTER(result);
}
