#ifndef GENOTYPE_H
#define GENOTYPE_H

#include "postgres.h"

typedef struct GenotypeRun
{
    int32 length;
    int32 value;
} GenotypeRun;

typedef struct Genotype
{
    int32 vl_len_;
    int32 chrom;
    int32 start;
    int32 end;
    int32 nruns;
    GenotypeRun runs[FLEXIBLE_ARRAY_MEMBER];
} Genotype;

extern void genotype_validate(const Genotype *genotype);

#endif
