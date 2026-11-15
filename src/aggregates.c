
#include "postgres.h"
#include "fmgr.h"
#include "libpq/pqformat.h"
#include "utils/memutils.h"
#include "varatt.h"

#include <limits.h>
#include <stddef.h>
#include <string.h>

/*
 * Keep this layout consistent with dna.c.
 */
typedef struct Dna
{
    int32 vl_len_;
    int32 chrom;
    int32 start;
    int32 end;
    char letters[FLEXIBLE_ARRAY_MEMBER];
} Dna;


/*
 * Keep these layouts consistent with genotype.c.
 */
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

/*
 * Four counters per genomic position:
 *   0 = A
 *   1 = C
 *   2 = G
 *   3 = T
 *
 * N bases are ignored.
 */
typedef struct ReferenceState
{
    int32 chrom;
    int32 start;
    int32 end;
    int32 sequence_length;
    int64 counts[FLEXIBLE_ARRAY_MEMBER];
} ReferenceState;

#define REFERENCE_STATE_MAGIC 0x52454631
#define REFERENCE_STATE_VERSION 1

PG_FUNCTION_INFO_V1(reference_transfn);
PG_FUNCTION_INFO_V1(reference_combine);
PG_FUNCTION_INFO_V1(reference_final);
PG_FUNCTION_INFO_V1(reference_serialize);
PG_FUNCTION_INFO_V1(reference_deserialize);

static Size
reference_state_size(int32 sequence_length)
{
    Size count_size;
    Size total_size;

    if (sequence_length <= 0)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("reference sequence length must be positive")));

    if ((Size) sequence_length >
        (MaxAllocSize - offsetof(ReferenceState, counts)) /
        (4 * sizeof(int64)))
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("reference aggregate state is too large")));

    count_size = (Size) sequence_length * 4 * sizeof(int64);
    total_size = offsetof(ReferenceState, counts) + count_size;

    return total_size;
}

static MemoryContext
reference_aggregate_context(FunctionCallInfo fcinfo)
{
    MemoryContext context;

    if (!AggCheckCallContext(fcinfo, &context))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_EXCEPTION),
                 errmsg("reference aggregate function called outside aggregate context")));

    return context;
}

static ReferenceState *
reference_state_create(MemoryContext context,
                       int32 chrom, int32 start, int32 end,
                       int32 sequence_length)
{
    Size size;
    ReferenceState *state;

    size = reference_state_size(sequence_length);

    state = MemoryContextAllocZero(context, size);

    state->chrom = chrom;
    state->start = start;
    state->end = end;
    state->sequence_length = sequence_length;

    return state;
}

static ReferenceState *
reference_state_copy(MemoryContext context,
                     const ReferenceState *source)
{
    Size size;
    ReferenceState *copy;

    size = reference_state_size(source->sequence_length);
    copy = MemoryContextAlloc(context, size);

    memcpy(copy, source, size);

    return copy;
}

static int32
reference_base_index(char base)
{
    switch (base)
    {
        case 'A':
            return 0;
        case 'C':
            return 1;
        case 'G':
            return 2;
        case 'T':
            return 3;
        case 'N':
            return -1;
        default:
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid DNA base in reference aggregate: \"%c\"",
                            base)));
    }

    pg_unreachable();
}

/*
 * Transition function:
 * Add one DNA sequence to the per-position base counters.
 */
Datum
reference_transfn(PG_FUNCTION_ARGS)
{
    ReferenceState *state;
    Dna *dna;
    MemoryContext aggregate_context;
    int32 sequence_length;
    int32 i;

    state = PG_ARGISNULL(0) ? NULL :
            (ReferenceState *) PG_GETARG_POINTER(0);

    if (PG_ARGISNULL(1))
    {
        if (state == NULL)
            PG_RETURN_NULL();

        PG_RETURN_POINTER(state);
    }

    dna = (Dna *) PG_GETARG_VARLENA_P(1);

    if (VARSIZE(dna) < offsetof(Dna, letters))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid DNA datum in reference aggregate")));

    sequence_length =
        VARSIZE(dna) - offsetof(Dna, letters);

    if (sequence_length <= 0 ||
        (int64) dna->end - dna->start + 1 != sequence_length ||
        dna->chrom <= 0 || dna->start <= 0 || dna->end < dna->start)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genomic region or sequence length in DNA datum")));

    aggregate_context = reference_aggregate_context(fcinfo);

    if (state == NULL)
    {
        state = reference_state_create(
            aggregate_context,
            dna->chrom,
            dna->start,
            dna->end,
            sequence_length);
    }
    else if (state->chrom != dna->chrom ||
             state->start != dna->start ||
             state->end != dna->end ||
             state->sequence_length != sequence_length)
    {
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("DNA values must cover the same genomic region"),
                 errdetail("Expected %d:%d-%d but received %d:%d-%d.",
                           state->chrom, state->start, state->end,
                           dna->chrom, dna->start, dna->end)));
    }

    for (i = 0; i < sequence_length; i++)
    {
        int32 base_index;

        base_index = reference_base_index(dna->letters[i]);

        if (base_index >= 0)
        {
            int64 *count = &state->counts[(Size) i * 4 + base_index];

            if (*count == PG_INT64_MAX)
                ereport(ERROR,
                        (errcode(ERRCODE_NUMERIC_VALUE_OUT_OF_RANGE),
                         errmsg("reference base count overflow")));

            (*count)++;
        }
    }

    PG_FREE_IF_COPY(dna, 1);

    PG_RETURN_POINTER(state);
}

/*
 * Combine function:
 * Merge two partial aggregate states produced by parallel workers.
 */
Datum
reference_combine(PG_FUNCTION_ARGS)
{
    ReferenceState *state1;
    ReferenceState *state2;
    MemoryContext aggregate_context;
    int32 i;
    Size count_entries;

    state1 = PG_ARGISNULL(0) ? NULL :
             (ReferenceState *) PG_GETARG_POINTER(0);

    state2 = PG_ARGISNULL(1) ? NULL :
             (ReferenceState *) PG_GETARG_POINTER(1);

    if (state1 == NULL && state2 == NULL)
        PG_RETURN_NULL();

    aggregate_context = reference_aggregate_context(fcinfo);

    if (state1 == NULL)
        PG_RETURN_POINTER(reference_state_copy(aggregate_context, state2));

    if (state2 == NULL)
        PG_RETURN_POINTER(state1);

    if (state1->chrom != state2->chrom ||
        state1->start != state2->start ||
        state1->end != state2->end ||
        state1->sequence_length != state2->sequence_length)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("cannot combine reference states for different genomic regions")));

    count_entries = (Size) state1->sequence_length * 4;

    for (i = 0; i < (int32) count_entries; i++)
    {
        if (state2->counts[i] > PG_INT64_MAX - state1->counts[i])
            ereport(ERROR,
                    (errcode(ERRCODE_NUMERIC_VALUE_OUT_OF_RANGE),
                     errmsg("reference base count overflow")));

        state1->counts[i] += state2->counts[i];
    }

    PG_RETURN_POINTER(state1);
}

/*
 * Final function:
 * Select the most frequent base at each position.
 * Ties are resolved by A, C, G, T order.
 * If all counts are zero, emit N.
 */
Datum
reference_final(PG_FUNCTION_ARGS)
{
    ReferenceState *state;
    Dna *result;
    Size total_size;
    int32 i;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    state = (ReferenceState *) PG_GETARG_POINTER(0);

    total_size = offsetof(Dna, letters) +
                 (Size) state->sequence_length;

    if (total_size > MaxAllocSize)
        ereport(ERROR,
                (errcode(ERRCODE_PROGRAM_LIMIT_EXCEEDED),
                 errmsg("reference DNA result is too large")));

    result = (Dna *) palloc0(total_size);
    SET_VARSIZE(result, total_size);

    result->chrom = state->chrom;
    result->start = state->start;
    result->end = state->end;

    for (i = 0; i < state->sequence_length; i++)
    {
        int32 base;
        int32 best_base = -1;
        int64 best_count = 0;

        for (base = 0; base < 4; base++)
        {
            int64 count = state->counts[(Size) i * 4 + base];

            /*
             * Strict greater-than preserves A > C > G > T
             * as the tie-breaking priority.
             */
            if (count > best_count)
            {
                best_count = count;
                best_base = base;
            }
        }

        if (best_base < 0)
            result->letters[i] = 'N';
        else
        {
            static const char bases[] = {'A', 'C', 'G', 'T'};
            result->letters[i] = bases[best_base];
        }
    }

    PG_RETURN_POINTER(result);
}

/*
 * Serialize a partial aggregate state for parallel workers.
 */
Datum
reference_serialize(PG_FUNCTION_ARGS)
{
    ReferenceState *state;
    StringInfoData buffer;
    int32 i;
    Size count_entries;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    state = (ReferenceState *) PG_GETARG_POINTER(0);

    pq_begintypsend(&buffer);

    pq_sendint32(&buffer, REFERENCE_STATE_MAGIC);
    pq_sendint32(&buffer, REFERENCE_STATE_VERSION);
    pq_sendint32(&buffer, state->chrom);
    pq_sendint32(&buffer, state->start);
    pq_sendint32(&buffer, state->end);
    pq_sendint32(&buffer, state->sequence_length);

    count_entries = (Size) state->sequence_length * 4;

    for (i = 0; i < (int32) count_entries; i++)
        pq_sendint64(&buffer, state->counts[i]);

    PG_RETURN_BYTEA_P(pq_endtypsend(&buffer));
}

/*
 * Deserialize a partial aggregate state.
 */
Datum
reference_deserialize(PG_FUNCTION_ARGS)
{
    bytea *serialized;
    StringInfoData buffer;
    MemoryContext aggregate_context;
    ReferenceState *state;
    int32 magic;
    int32 version;
    int32 chrom;
    int32 start;
    int32 end;
    int32 sequence_length;
    int32 i;
    Size expected_size;
    Size count_entries;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    serialized = PG_GETARG_BYTEA_PP(0);

    buffer.data = VARDATA_ANY(serialized);
    buffer.len = VARSIZE_ANY_EXHDR(serialized);
    buffer.maxlen = buffer.len;
    buffer.cursor = 0;

    if (buffer.len < 24)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("invalid serialized reference aggregate state")));

    magic = pq_getmsgint(&buffer, 4);
    version = pq_getmsgint(&buffer, 4);
    chrom = pq_getmsgint(&buffer, 4);
    start = pq_getmsgint(&buffer, 4);
    end = pq_getmsgint(&buffer, 4);
    sequence_length = pq_getmsgint(&buffer, 4);

    if (magic != REFERENCE_STATE_MAGIC ||
        version != REFERENCE_STATE_VERSION)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("unrecognized serialized reference aggregate state")));

    if (chrom <= 0 || start <= 0 || end < start ||
        (int64) end - start + 1 != sequence_length)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("invalid genomic region in serialized reference state")));

    expected_size = 24 + reference_state_size(sequence_length) -
                    offsetof(ReferenceState, counts);

    if ((Size) buffer.len != expected_size)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("incorrect serialized reference state length")));

    aggregate_context = reference_aggregate_context(fcinfo);

    state = reference_state_create(
        aggregate_context, chrom, start, end, sequence_length);

    count_entries = (Size) sequence_length * 4;

    for (i = 0; i < (int32) count_entries; i++)
    {
        int64 count = pq_getmsgint64(&buffer);

        if (count < 0)
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                     errmsg("negative base count in serialized reference state")));

        state->counts[i] = count;
    }

    pq_getmsgend(&buffer);

    PG_FREE_IF_COPY(serialized, 0);

    PG_RETURN_POINTER(state);
}

/*
 * Genetic distance aggregate.
 *
 * The state accumulates the sum of absolute allele differences and
 * the number of positions where both genotypes have known values.
 * It deliberately does not store chromosome coordinates because
 * separate input rows may represent different chromosomes.
 */
typedef struct GeneticDistanceState
{
    int64 difference_sum;
    int64 known_positions;
} GeneticDistanceState;

#define GENETIC_DISTANCE_STATE_MAGIC 0x47445331
#define GENETIC_DISTANCE_STATE_VERSION 1

PG_FUNCTION_INFO_V1(genetic_distance_transfn);
PG_FUNCTION_INFO_V1(genetic_distance_combine);
PG_FUNCTION_INFO_V1(genetic_distance_final);
PG_FUNCTION_INFO_V1(genetic_distance_serialize);
PG_FUNCTION_INFO_V1(genetic_distance_deserialize);


/*
 * Validate a genotype datum before reading its RLE runs.
 */
static void
genetic_distance_validate_genotype(const Genotype *genotype)
{
    Size expected_size;
    int64 expected_length;
    int64 total_length = 0;
    int32 i;

    if (VARSIZE(genotype) < offsetof(Genotype, runs))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genotype datum header")));

    if (genotype->chrom <= 0 ||
        genotype->start <= 0 ||
        genotype->end < genotype->start ||
        genotype->nruns <= 0)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genotype metadata")));

    if ((Size) genotype->nruns >
        (MaxAllocSize - offsetof(Genotype, runs)) /
        sizeof(GenotypeRun))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genotype run count")));

    expected_size = offsetof(Genotype, runs) +
                    (Size) genotype->nruns * sizeof(GenotypeRun);

    if (VARSIZE(genotype) != expected_size)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("incorrect genotype datum size")));

    expected_length = (int64) genotype->end - genotype->start + 1;

    for (i = 0; i < genotype->nruns; i++)
    {
        const GenotypeRun *run = &genotype->runs[i];

        if (run->length <= 0 || run->value < 0 || run->value > 3)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("invalid genotype run")));

        if (i > 0 &&
            run->value == genotype->runs[i - 1].value)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("non-canonical genotype: adjacent runs have equal values")));

        total_length += run->length;

        if (total_length > expected_length)
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_CORRUPTED),
                     errmsg("genotype runs exceed genomic region length")));
    }

    if (total_length != expected_length)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("genotype runs do not cover the genomic region")));
}


/*
 * Transition function.
 *
 * Compare two genotypes from one chromosome/region pair using RLE.
 * Unknown values (3) are excluded from both the sum and denominator.
 */
Datum
genetic_distance_transfn(PG_FUNCTION_ARGS)
{
    GeneticDistanceState *state;
    Genotype *g1;
    Genotype *g2;
    MemoryContext aggregate_context;
    int32 i = 0;
    int32 j = 0;
    int32 remaining1;
    int32 remaining2;

    state = PG_ARGISNULL(0) ? NULL :
            (GeneticDistanceState *) PG_GETARG_POINTER(0);

    /* Ignore a row if either genotype is NULL. */
    if (PG_ARGISNULL(1) || PG_ARGISNULL(2))
    {
        if (state == NULL)
            PG_RETURN_NULL();

        PG_RETURN_POINTER(state);
    }

    g1 = (Genotype *) PG_GETARG_VARLENA_P(1);
    g2 = (Genotype *) PG_GETARG_VARLENA_P(2);

    genetic_distance_validate_genotype(g1);
    genetic_distance_validate_genotype(g2);

    if (g1->chrom != g2->chrom ||
        g1->start != g2->start ||
        g1->end != g2->end)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("genotypes must cover the same genomic region"),
                 errdetail("Received %d:%d-%d and %d:%d-%d.",
                           g1->chrom, g1->start, g1->end,
                           g2->chrom, g2->start, g2->end)));

    aggregate_context = NULL;

    if (state == NULL)
    {
        if (!AggCheckCallContext(fcinfo, &aggregate_context))
            ereport(ERROR,
                    (errcode(ERRCODE_DATA_EXCEPTION),
                     errmsg("genetic_distance called outside aggregate context")));

        state = MemoryContextAllocZero(
            aggregate_context, sizeof(GeneticDistanceState));
    }

    remaining1 = g1->runs[0].length;
    remaining2 = g2->runs[0].length;

    while (i < g1->nruns && j < g2->nruns)
    {
        int32 overlap = Min(remaining1, remaining2);
        int32 value1 = g1->runs[i].value;
        int32 value2 = g2->runs[j].value;

        if (value1 != 3 && value2 != 3)
        {
            int32 difference = (value1 > value2)
                               ? value1 - value2
                               : value2 - value1;

            if (state->known_positions > PG_INT64_MAX - overlap)
                ereport(ERROR,
                        (errcode(ERRCODE_NUMERIC_VALUE_OUT_OF_RANGE),
                         errmsg("genetic distance position count overflow")));

            if (difference != 0 &&
                (int64) difference >
                (PG_INT64_MAX - state->difference_sum) / overlap)
                ereport(ERROR,
                        (errcode(ERRCODE_NUMERIC_VALUE_OUT_OF_RANGE),
                         errmsg("genetic distance sum overflow")));

            state->difference_sum += (int64) difference * overlap;
            state->known_positions += overlap;
        }

        remaining1 -= overlap;
        remaining2 -= overlap;

        if (remaining1 == 0)
        {
            i++;

            if (i < g1->nruns)
                remaining1 = g1->runs[i].length;
        }

        if (remaining2 == 0)
        {
            j++;

            if (j < g2->nruns)
                remaining2 = g2->runs[j].length;
        }
    }

    PG_FREE_IF_COPY(g1, 1);
    PG_FREE_IF_COPY(g2, 2);

    PG_RETURN_POINTER(state);
}


/*
 * Combine partial states from parallel workers.
 */
Datum
genetic_distance_combine(PG_FUNCTION_ARGS)
{
    GeneticDistanceState *state1;
    GeneticDistanceState *state2;
    MemoryContext aggregate_context;

    state1 = PG_ARGISNULL(0) ? NULL :
             (GeneticDistanceState *) PG_GETARG_POINTER(0);

    state2 = PG_ARGISNULL(1) ? NULL :
             (GeneticDistanceState *) PG_GETARG_POINTER(1);

    if (state1 == NULL && state2 == NULL)
        PG_RETURN_NULL();

    if ((state1 != NULL &&
         (state1->difference_sum < 0 || state1->known_positions < 0)) ||
        (state2 != NULL &&
         (state2->difference_sum < 0 || state2->known_positions < 0)))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genetic distance aggregate state")));

    if (!AggCheckCallContext(fcinfo, &aggregate_context))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_EXCEPTION),
                 errmsg("genetic_distance combine called outside aggregate context")));

    if (state1 == NULL)
    {
        state1 = MemoryContextAlloc(
            aggregate_context, sizeof(GeneticDistanceState));

        memcpy(state1, state2, sizeof(GeneticDistanceState));

        PG_RETURN_POINTER(state1);
    }

    if (state2 == NULL)
        PG_RETURN_POINTER(state1);

    if (state2->difference_sum >
        PG_INT64_MAX - state1->difference_sum)
        ereport(ERROR,
                (errcode(ERRCODE_NUMERIC_VALUE_OUT_OF_RANGE),
                 errmsg("genetic distance sum overflow")));

    if (state2->known_positions >
        PG_INT64_MAX - state1->known_positions)
        ereport(ERROR,
                (errcode(ERRCODE_NUMERIC_VALUE_OUT_OF_RANGE),
                 errmsg("genetic distance position count overflow")));

    state1->difference_sum += state2->difference_sum;
    state1->known_positions += state2->known_positions;

    PG_RETURN_POINTER(state1);
}


/*
 * Final result:
 *
 *     difference_sum / (2 * known_positions)
 *
 * Return NULL if there are no positions known in both genotypes.
 */
Datum
genetic_distance_final(PG_FUNCTION_ARGS)
{
    GeneticDistanceState *state;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    state = (GeneticDistanceState *) PG_GETARG_POINTER(0);

    if (state->difference_sum < 0 || state->known_positions < 0)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genetic distance aggregate state")));

    if (state->known_positions == 0)
        PG_RETURN_NULL();

    PG_RETURN_FLOAT8(
        (double) state->difference_sum /
        (2.0 * (double) state->known_positions));
}


/*
 * Serialize a partial state for parallel aggregation.
 */
Datum
genetic_distance_serialize(PG_FUNCTION_ARGS)
{
    GeneticDistanceState *state;
    StringInfoData buffer;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    state = (GeneticDistanceState *) PG_GETARG_POINTER(0);

    if (state->difference_sum < 0 || state->known_positions < 0)
        ereport(ERROR,
                (errcode(ERRCODE_DATA_CORRUPTED),
                 errmsg("invalid genetic distance aggregate state")));

    pq_begintypsend(&buffer);

    pq_sendint32(&buffer, GENETIC_DISTANCE_STATE_MAGIC);
    pq_sendint32(&buffer, GENETIC_DISTANCE_STATE_VERSION);
    pq_sendint64(&buffer, state->difference_sum);
    pq_sendint64(&buffer, state->known_positions);

    PG_RETURN_BYTEA_P(pq_endtypsend(&buffer));
}


/*
 * Deserialize a partial state from a parallel worker.
 */
Datum
genetic_distance_deserialize(PG_FUNCTION_ARGS)
{
    bytea *serialized;
    StringInfoData buffer;
    MemoryContext aggregate_context;
    GeneticDistanceState *state;
    int32 magic;
    int32 version;
    int64 difference_sum;
    int64 known_positions;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    serialized = PG_GETARG_BYTEA_PP(0);

    buffer.data = VARDATA_ANY(serialized);
    buffer.len = VARSIZE_ANY_EXHDR(serialized);
    buffer.maxlen = buffer.len;
    buffer.cursor = 0;

    if (buffer.len != 24)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("invalid serialized genetic distance state")));

    magic = pq_getmsgint(&buffer, 4);
    version = pq_getmsgint(&buffer, 4);
    difference_sum = pq_getmsgint64(&buffer);
    known_positions = pq_getmsgint64(&buffer);

    if (magic != GENETIC_DISTANCE_STATE_MAGIC ||
        version != GENETIC_DISTANCE_STATE_VERSION)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("unrecognized serialized genetic distance state")));

    if (difference_sum < 0 || known_positions < 0)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_BINARY_REPRESENTATION),
                 errmsg("negative value in serialized genetic distance state")));

    pq_getmsgend(&buffer);

    if (!AggCheckCallContext(fcinfo, &aggregate_context))
        ereport(ERROR,
                (errcode(ERRCODE_DATA_EXCEPTION),
                 errmsg("genetic_distance deserialize called outside aggregate context")));

    state = MemoryContextAlloc(
        aggregate_context, sizeof(GeneticDistanceState));

    state->difference_sum = difference_sum;
    state->known_positions = known_positions;

    PG_FREE_IF_COPY(serialized, 0);

    PG_RETURN_POINTER(state);
}
