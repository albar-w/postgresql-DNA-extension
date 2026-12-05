#ifndef GENOMIC_REGION_H
#define GENOMIC_REGION_H
#include "postgres.h"
#include "fmgr.h"

// Datum conversion helpers for our pass-by-reference type. 
#define DatumGetGenomicRegionP(X) ((GenomicRegion *) DatumGetPointer(X))
#define GenomicRegionPGetDatum(X) PointerGetDatum(X)
#define PG_GETARG_GENOMIC_REGION_P(n) DatumGetGenomicRegionP(PG_GETARG_DATUM(n))
#define PG_RETURN_GENOMIC_REGION_P(x) return GenomicRegionPGetDatum(x)

typedef struct GenomicRegion
{
    int32 chrom;
    int32 start;
    int32 end;
} GenomicRegion;

// function utilized by other files defined inside genomic_region.c 
extern Datum genomic_region_in(PG_FUNCTION_ARGS);
extern Datum genomic_region_out(PG_FUNCTION_ARGS);
extern Datum genomic_region_constructor(PG_FUNCTION_ARGS);

#endif
