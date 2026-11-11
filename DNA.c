#include <math.h>
#include <float.h>
#include <stdlib.h>

#include "postgres.h"
#include "fmgr.h"
#include "libpq/pqformat.h"
#include "utils/fmgrprotos.h"

PG_MODULE_MAGIC;


/* Structure to represent genomic regions */
typedef struct
{
  int    a,
         b,
         c;
} genomic_region;

/* fmgr macros complex type */

#define DatumGetGenomicRegionP(X)  ((genomic_region *) DatumGetPointer(X))
#define GenomicRegionPGetDatum(X)  PointerGetDatum(X)
#define PG_GETARG_GENOMIC_REGION_P(n) DatumGetGenomicRegionP(PG_GETARG_DATUM(n))
#define PG_RETURN_GENOMIC_REGION_P(x) return GenomicRegionPGetDatum(x)

/*****************************************************************************/

static genomic_region *
genomic_region_make(int a, int b, int c)
{
  genomic_region *r = palloc0(sizeof(genomic_region));
  r->a = a;
  r->b = b;
  r->c = c;
  return r;
}

/*****************************************************************************/

static void
p_whitespace(char **str)
{
  while (**str == ' ' || **str == '\n' || **str == '\r' || **str == '\t')
    *str += 1;
}

static void
ensure_end_input(char **str, bool end)
{
  if (end)
  {
    p_whitespace(str);
    if (**str != 0)
      ereport(ERROR, (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
        errmsg("Could not parse temporal value")));
  }
}


static bool
p_colan(char **str)
{
  p_whitespace(str);
  if (**str == ':')
  {
    *str += 1;
    return true;
  }
  return false;
}

static bool
p_hyphen(char **str)
{
  p_whitespace(str);
  if (**str == '-')
  {
    *str += 1;
    return true;
  }
  return false;
}

static int
int_parse(char **str)
{
  char *nextstr = *str;
  int result = strtol(*str, &nextstr, 10);
  if (result < 0)
    ereport(ERROR, (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
      errmsg("Integer value must be non-negative")));
  if (*str == nextstr)
    ereport(ERROR, (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
      errmsg("Invalid input syntax for type integer")));
  *str = nextstr;
  return result;
}

static genomic_region *
genomic_region_parse(char **str)
{
  int a, b, c;
  a = int_parse(str);
  if (!p_colan(str))
    ereport(ERROR, (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
      errmsg("Invalid input syntax for type genomic region")));
  b = int_parse(str);
  if (p_hyphen(str))
    c = int_parse(str);
  else 
    c = b;
  if (b > c)
    ereport(ERROR, (errcode(ERRCODE_INVALID_TEXT_REPRESENTATION),
      errmsg("Invalid input syntax for type genomic region: start must be less than or equal to end")));
  ensure_end_input(str, true);
  return genomic_region_make(a, b, c);
}

static char *
genomic_region_to_str(const genomic_region *r)
{
  char *result = psprintf("%d:%d-%d", r->a, r->b, r->c);
  return result;
}

/*****************************************************************************/

PG_FUNCTION_INFO_V1(genomic_region_in);
Datum
genomic_region_in(PG_FUNCTION_ARGS)
{
  char *str = PG_GETARG_CSTRING(0);
  PG_RETURN_GENOMIC_REGION_P(genomic_region_parse(&str));
}

PG_FUNCTION_INFO_V1(genomic_region_out);
Datum
genomic_region_out(PG_FUNCTION_ARGS)
{
  genomic_region *r = PG_GETARG_GENOMIC_REGION_P(0);
  char *result = genomic_region_to_str(r);
  PG_FREE_IF_COPY(r, 0);
  PG_RETURN_CSTRING(result);
}

PG_FUNCTION_INFO_V1(genomic_region_cast_from_text);
Datum
genomic_region_cast_from_text(PG_FUNCTION_ARGS)
{
  text *txt = PG_GETARG_TEXT_P(0);
  char *str = DatumGetCString(DirectFunctionCall1(textout,
               PointerGetDatum(txt)));
  PG_RETURN_GENOMIC_REGION_P(genomic_region_parse(&str));
}

PG_FUNCTION_INFO_V1(genomic_region_cast_to_text);
Datum
genomic_region_cast_to_text(PG_FUNCTION_ARGS)
{
  genomic_region *r = PG_GETARG_GENOMIC_REGION_P(0);
  text *out = (text *)DirectFunctionCall1(textin,
            PointerGetDatum(genomic_region_to_str(r)));
  PG_FREE_IF_COPY(r, 0);
  PG_RETURN_TEXT_P(out);
}


PG_FUNCTION_INFO_V1(genomic_region_constructor);
Datum
genomic_region_constructor(PG_FUNCTION_ARGS)
{
  int32 a = PG_GETARG_INT32(0);
  int32 b = PG_GETARG_INT32(1);
  int32 c = PG_GETARG_INT32(2);
  PG_RETURN_GENOMIC_REGION_P(genomic_region_make(a, b, c));
}


PG_FUNCTION_INFO_V1(genomic_region_recv);
Datum
genomic_region_recv(PG_FUNCTION_ARGS)
{
  StringInfo  buf = (StringInfo) PG_GETARG_POINTER(0);
  genomic_region *r = (genomic_region *) palloc(sizeof(genomic_region));
  r->a = pq_getmsgint(buf, 4);
  r->b = pq_getmsgint(buf, 4);
  r->c = pq_getmsgint(buf, 4);
  PG_RETURN_GENOMIC_REGION_P(r);
}

PG_FUNCTION_INFO_V1(genomic_region_send);
Datum
genomic_region_send(PG_FUNCTION_ARGS)
{
  genomic_region *r = PG_GETARG_GENOMIC_REGION_P(0);
  StringInfoData buf;
  pq_begintypsend(&buf);
  pq_sendint32(&buf, r->a);
  pq_sendint32(&buf, r->b);
  pq_sendint32(&buf, r->c);
  PG_FREE_IF_COPY(r, 0);
  PG_RETURN_BYTEA_P(pq_endtypsend(&buf));
}

PG_FUNCTION_INFO_V1(genomic_region_chrom);
Datum
genomic_region_chrom(PG_FUNCTION_ARGS)
{
  genomic_region *r = PG_GETARG_GENOMIC_REGION_P(0);
  double result = r->a;
  PG_FREE_IF_COPY(r, 0);
  PG_RETURN_INT32(result);
}

PG_FUNCTION_INFO_V1(genomic_region_start);
Datum
genomic_region_start(PG_FUNCTION_ARGS)
{
  genomic_region *r = PG_GETARG_GENOMIC_REGION_P(0);
  double result = r->b;
  PG_FREE_IF_COPY(r, 0);
  PG_RETURN_INT32(result);
}

PG_FUNCTION_INFO_V1(genomic_region_end);
Datum
genomic_region_end(PG_FUNCTION_ARGS)
{
  genomic_region *r = PG_GETARG_GENOMIC_REGION_P(0);
  double result = r->c;
  PG_FREE_IF_COPY(r, 0);
  PG_RETURN_INT32(result);
}

PG_FUNCTION_INFO_V1(genomic_region_overlap);
Datum
genomic_region_overlap(PG_FUNCTION_ARGS)
{
  genomic_region *r1 = PG_GETARG_GENOMIC_REGION_P(0);
  genomic_region *r2 = PG_GETARG_GENOMIC_REGION_P(1);
  bool result;
  if (r1->a != r2->a)
    result = false;
  else
    result = (r1->c >= r2->b && r2->c >= r1->b);
  PG_FREE_IF_COPY(r1, 0);
  PG_FREE_IF_COPY(r2, 1);
  PG_RETURN_BOOL(result);
}

PG_FUNCTION_INFO_V1(genomic_region_eq);
Datum
genomic_region_eq(PG_FUNCTION_ARGS)
{
  genomic_region *r1 = PG_GETARG_GENOMIC_REGION_P(0);
  genomic_region *r2 = PG_GETARG_GENOMIC_REGION_P(1);
  bool result;
  if (r1->a == r2->a && r1->b == r2->b && r1->c == r2->c)
    result = true;
  else
    result = false;
  PG_FREE_IF_COPY(r1, 0);
  PG_FREE_IF_COPY(r2, 1);
  PG_RETURN_BOOL(result);
}

PG_FUNCTION_INFO_V1(genomic_region_lt);
Datum
genomic_region_lt(PG_FUNCTION_ARGS)
{
  genomic_region *r1 = PG_GETARG_GENOMIC_REGION_P(0);
  genomic_region *r2 = PG_GETARG_GENOMIC_REGION_P(1);
  bool result;
  if (r1->a != r2->a)
    result = false;
  else if (r1->b > r2-> b || r2->c > r1->c)
    result = false;
  else
    result = true;
  PG_FREE_IF_COPY(r1, 0);
  PG_FREE_IF_COPY(r2, 1);
  PG_RETURN_BOOL(result);
}

PG_FUNCTION_INFO_V1(genomic_region_rt);
Datum
genomic_region_rt(PG_FUNCTION_ARGS)
{
  genomic_region *r1 = PG_GETARG_GENOMIC_REGION_P(0);
  genomic_region *r2 = PG_GETARG_GENOMIC_REGION_P(1);
  bool result;
  if (r1->a != r2->a)
    result = false;
  else if (r2->b > r1-> b || r1->c > r2->c)
    result = false;
  else
    result = true;
  PG_FREE_IF_COPY(r1, 0);
  PG_FREE_IF_COPY(r2, 1);
  PG_RETURN_BOOL(result);
}