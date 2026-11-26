#ifndef DNA_H
#define DNA_H

#include "postgres.h"
#include "fmgr.h"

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

/* Datum conversion helpers for the variable-length DNA type. */
#define DatumGetDnaP(X) \
    ((Dna *) PG_DETOAST_DATUM(X))

#define DnaPGetDatum(X) \
    PointerGetDatum(X)

#define PG_GETARG_DNA_P(n) \
    DatumGetDnaP(PG_GETARG_DATUM(n))

#define PG_RETURN_DNA_P(x) \
    return DnaPGetDatum(x)

#endif
