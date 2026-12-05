#include "postgres.h"
#include "access/detoast.h"
#include "fmgr.h"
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

// Fetch and validate the fixed-size metadata prefix of a DNA value.
static Dna * dna_metadata_slice(Datum datum)
{
    Size metadata_size = offsetof(Dna, letters) - VARHDRSZ;
    Dna *header;
    //detoast only the region section, not the letters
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
    //2:1001-1007 CACGACA - raw user text, casted void * to char*
    char *input = PG_GETARG_CSTRING(0);
    const char *region_start; //ptr to start of whole input
    const char *separator;
    const char *letters;
    const char *sequence_end;
    //input string before letters 
    char *region_text;
    int32 len;
    //needed to call the genomic_region_in 
    Datum region_datum;
    GenomicRegion *region;
    Dna *result;

    region_start = input;
    // Check for spaces before actual input and remove by moving ptr
    while (*region_start && isspace(*region_start))
        region_start++;
    // Find the whitespace separating the region and sequence.
    separator = region_start;
    //Get the separator ptr right before letter sequence
    while (*separator && !isspace(*separator))
        separator++;
    if (*separator == '\0')
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("invalid input syntax for dna"),
                 errdetail("Expected format: chromosome:start-end SEQUENCE.")));
    }
    {
        //calculate the length of the region text
        Size region_len = (Size)(separator - region_start);
        //allocate memory for the region text plus one for the null terminator
        region_text = (char *) palloc(region_len + 1);
        //copy the region text to the allocated memory
        memcpy(region_text, region_start, region_len);
        region_text[region_len] = '\0';
    }
    letters = separator + 1;
    //preventative
    while (*letters && isspace(*letters))
        letters++;
    //get the end of the sequence
    sequence_end = letters + strlen(letters);
    //preventative: remove trailing whitespace
    while (sequence_end > letters && isspace(sequence_end[-1]))
        sequence_end--;
    //length of the letter sequence
    len = (int32) (sequence_end - letters);
    if (len == 0)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
                 errmsg("DNA sequence cannot be empty")));
    }
    
    //use genomic region to separate chromosome start end and define dna 
    // genomic_region_in for parsing, need to pass cstringgetdatum cause the fx doesnt expect string 
    // converts a standard char * null terminated into a generic Datum
    region_datum = DirectFunctionCall1(genomic_region_in,CStringGetDatum(region_text));
    region = DatumGetGenomicRegionP(region_datum);
    result = dna_make(region->chrom, region->start, region->end,letters, len); //make the dna value

    pfree(region);
    pfree(region_text);
    PG_RETURN_DNA_P(result);//datum
}

// Convert a DNA value to its original text representation. 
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
    //change from *char to datum 
    PG_RETURN_CSTRING(result);
}

// SQL constructor: dna(region, letters).
PG_FUNCTION_INFO_V1(dna_constructor);
Datum dna_constructor(PG_FUNCTION_ARGS)
{
    GenomicRegion *region = PG_GETARG_GENOMIC_REGION_P(0);
    text *sequence_text = PG_GETARG_TEXT_PP(1);//text is the sql type, varlena, no null term, points to header not letter
    int32 len = VARSIZE_ANY_EXHDR(sequence_text);//
    char *letters = VARDATA_ANY(sequence_text);//poiints to letters 
    Dna *result;

    result = dna_make(region->chrom, region->start, region->end,letters, len);

    PG_FREE_IF_COPY(sequence_text, 1);
    PG_RETURN_DNA_P(result);
}

// Return the genomic region associated with a DNA value without detoasting completely 
PG_FUNCTION_INFO_V1(dna_region);
Datum dna_region(PG_FUNCTION_ARGS)
{
    //pg_getarg_datum so that no detoast
    Datum datum = PG_GETARG_DATUM(0);
    Dna *header;
    Datum result;
    //get only region
    header = dna_metadata_slice(datum);

    result = DirectFunctionCall3(
        genomic_region_constructor,
        Int32GetDatum(header->chrom),//change int into datum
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
    //just detoastes the vl_len header 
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
    Datum datum = PG_GETARG_DATUM(0);//dna not detoasted
    GenomicRegion *requested = PG_GETARG_GENOMIC_REGION_P(1);

    Dna *header;
    struct varlena *sequence_slice;
    int32 sequence_length;
    int64 offset;
    int64 requested_length;
    Dna *result;

    header = dna_metadata_slice(datum);
    sequence_length = dna_raw_sequence_length(datum);

    //ensure same chromosome in dna and region requested
    if (requested->chrom != header->chrom)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("requested chromosome does not match DNA chromosome"),
                 errdetail("Requested chromosome is %d, but DNA chromosome is %d.",
                           requested->chrom, header->chrom)));
    }

    //prevention check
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
    requested_length =(int64) requested->end - (int64) requested->start + 1;

    //ensure the requested length is within the bounds of the dna sequence
    if (offset + requested_length > sequence_length ||
        (int64) offsetof(Dna, letters) + offset > INT32_MAX)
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
    sequence_slice = PG_DETOAST_DATUM_SLICE(datum,(int32) (offsetof(Dna, letters) - VARHDRSZ + offset),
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
