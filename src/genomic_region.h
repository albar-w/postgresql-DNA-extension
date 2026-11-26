#ifndef GENOMIC_REGION_H
#define GENOMIC_REGION_H

#include "postgres.h"
#include "fmgr.h"

typedef struct GenomicRegion
{
    int32 chrom;
    int32 start;
    int32 end;
} GenomicRegion;

StaticAssertDecl(sizeof(GenomicRegion) == 12,
                 "GenomicRegion must match SQL INTERNALLENGTH");

/* Datum conversion helpers for our pass-by-reference type. */
#define DatumGetGenomicRegionP(X) \
    ((GenomicRegion *) DatumGetPointer(X))

#define GenomicRegionPGetDatum(X) \
    PointerGetDatum(X)

#define PG_GETARG_GENOMIC_REGION_P(n) \
    DatumGetGenomicRegionP(PG_GETARG_DATUM(n))

#define PG_RETURN_GENOMIC_REGION_P(x) \
    return GenomicRegionPGetDatum(x)

/* Shared function declarations */
extern Datum genomic_region_in(PG_FUNCTION_ARGS);
extern Datum genomic_region_out(PG_FUNCTION_ARGS);
extern Datum genomic_region_constructor(PG_FUNCTION_ARGS);

#endif
