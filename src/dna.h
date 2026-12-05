#ifndef DNA_H
#define DNA_H
<<<<<<< HEAD

#include "postgres.h"
#include "fmgr.h"

typedef struct Dna
{
	int32 vl_len_; /* varlena header */
	int32 chrom;
	int32 start;
	int32 end;
	char letters[FLEXIBLE_ARRAY_MEMBER];
} Dna;

/* Datum conversion helpers for the variable-length DNA type. */
=======
#include "postgres.h"
#include "fmgr.h"
// Datum conversion helpers for the variable-length DNA type.
>>>>>>> albar/project-refinements
#define DatumGetDnaP(X) ((Dna *) PG_DETOAST_DATUM(X))
#define DnaPGetDatum(X) PointerGetDatum(X)
#define PG_GETARG_DNA_P(n) DatumGetDnaP(PG_GETARG_DATUM(n))
#define PG_RETURN_DNA_P(x) return DnaPGetDatum(x)

<<<<<<< HEAD
=======
typedef struct Dna
{
    int32 vl_len_; //varlena header
    int32 chrom;
    int32 start;
    int32 end;
    char letters[FLEXIBLE_ARRAY_MEMBER];
} Dna;

>>>>>>> albar/project-refinements
#endif
