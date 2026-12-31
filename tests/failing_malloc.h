/*
 * Included before every source file of the copy of the library that
 * test_nomem links to. It sends the library's allocations to test_nomem.c,
 * which makes the one it is told to fail.
 */
#ifndef TESTH_FAILING_MALLOC_H
#define TESTH_FAILING_MALLOC_H

#include <stdlib.h>
#include <string.h>

void *failing_malloc (size_t size);
void *failing_calloc (size_t n, size_t size);
void *failing_realloc (void *p, size_t size);
void failing_free (void *p);

#define malloc(size)     failing_malloc (size)
#define calloc(n, size)  failing_calloc (n, size)
#define realloc(p, size) failing_realloc (p, size)
#define free(p)          failing_free (p)

#endif
