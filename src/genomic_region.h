#ifndef GENOMIC_REGION_H
#define GENOMIC_REGION_H
<<<<<<< HEAD

#include "postgres.h"
#include "fmgr.h"

typedef struct GenomicRegion
{
	int32 chrom;
	int32 start;
	int32 end;
} GenomicRegion;

/* Datum conversion helpers for our pass-by-reference type. */
=======
#include "postgres.h"
#include "fmgr.h"

// Datum conversion helpers for our pass-by-reference type. 
>>>>>>> albar/project-refinements
#define DatumGetGenomicRegionP(X) ((GenomicRegion *) DatumGetPointer(X))
#define GenomicRegionPGetDatum(X) PointerGetDatum(X)
#define PG_GETARG_GENOMIC_REGION_P(n) DatumGetGenomicRegionP(PG_GETARG_DATUM(n))
#define PG_RETURN_GENOMIC_REGION_P(x) return GenomicRegionPGetDatum(x)

<<<<<<< HEAD
/* Shared functions defined in genomic_region.c */
=======
typedef struct GenomicRegion
{
    int32 chrom;
    int32 start;
    int32 end;
} GenomicRegion;

// function utilized by other files defined inside genomic_region.c 
>>>>>>> albar/project-refinements
extern Datum genomic_region_in(PG_FUNCTION_ARGS);
extern Datum genomic_region_out(PG_FUNCTION_ARGS);
extern Datum genomic_region_constructor(PG_FUNCTION_ARGS);

#endif
