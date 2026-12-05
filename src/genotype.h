#ifndef GENOTYPE_H
#define GENOTYPE_H
<<<<<<< HEAD

=======
>>>>>>> albar/project-refinements
#include "postgres.h"

typedef struct GenotypeRun
{
<<<<<<< HEAD
	int32 length;
	int32 value;
=======
    int32 length;
    int32 value;
>>>>>>> albar/project-refinements
} GenotypeRun;

typedef struct Genotype
{
<<<<<<< HEAD
	int32 vl_len_;
	int32 chrom;
	int32 start;
	int32 end;
	int32 nruns;
	GenotypeRun runs[FLEXIBLE_ARRAY_MEMBER];
} Genotype;

=======
    int32 vl_len_;
    int32 chrom;
    int32 start;
    int32 end;
    int32 nruns;
    GenotypeRun runs[FLEXIBLE_ARRAY_MEMBER];
} Genotype;

extern void genotype_validate(const Genotype *genotype);

>>>>>>> albar/project-refinements
#endif
