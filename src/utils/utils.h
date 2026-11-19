/*
This file is a part of FAMSA software distributed under GNU GPL 3 licence.
The homepage of the FAMSA project is https://github.com/refresh-bio/FAMSA

Authors: Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Adam Gudys

*/

#ifndef _UTILS_H
#define _UTILS_H

#include "../core/defs.h"
#include <vector>

#ifdef _MSC_VER	
#include <immintrin.h>
#endif

// *******************************************************************
template<typename T>
T max4(T x1, T x2, T x3, T x4) 
{
	T p1 = (x1 > x2) ? x1 : x2;
	T p2 = (x3 > x4) ? x3 : x4;
	
	return (p1 > p2) ? p1 : p2;
}

// *******************************************************************
template<typename T>
T max8(T x1, T x2, T x3, T x4, T x5, T x6, T x7, T x8) 
{
	T m1 = max4(x1, x2, x3, x4);
	T m2 = max4(x5, x6, x7, x8);

	return (m1 > m2) ? m1 : m2;
}

// *******************************************************************
template<typename T>
void clear_vector(std::vector<T>& vec)
{
	std::vector<T>().swap(vec);
}

// *******************************************************************
template<typename T>
void delete_arr_ptr(T* &ptr)
{
	if (!ptr)
		return;

	delete[] ptr;
	ptr = nullptr;
}

// *******************************************************************
template<typename T>
void delete_ptr(T* &ptr)
{
	if (!ptr)
		return;

	delete ptr;
	ptr = nullptr;
}

// *******************************************************************
template<typename T>
void tpl_prefetch(T* ptr)
{
#ifdef _MSC_VER					// Visual C++
	_mm_prefetch((const char*) ptr, 2);
#endif
#ifdef __GNUC__
	//			__builtin_prefetch((&(*dist_vector)[pi[j + prefetch_offset]]), 1, 2);
	__builtin_prefetch(ptr, 1, 2);
#endif
}

// *******************************************************************
// Same as tpl_prefetch(), but with a non-temporal hint (_MM_HINT_NTA on
// MSVC / locality 0 on GCC): use this for read-only data with little or
// no expected reuse before it gets evicted again, so bringing it in
// doesn't push genuinely hot, reused data (e.g. distance tables) out of
// L1/L2/L3.
template<typename T>
void tpl_prefetch_nta(T* ptr)
{
#ifdef _MSC_VER					// Visual C++
	_mm_prefetch((const char*) ptr, 0);
#endif
#ifdef __GNUC__
	__builtin_prefetch(ptr, 0, 0);
#endif
}

// *******************************************************************
// tpl_prefetch_nta() only touches ptr's own 64B cache line - for a buffer
// read once with little reuse (like a candidate sequence's data), that
// covers just its first line; anything past it would otherwise be pulled
// in later by an ordinary, fully cache-polluting load inside the actual
// scan. This issues one non-temporal prefetch per 64B line covering the
// whole [ptr, ptr + n_elems * sizeof(T)) range instead.
template<typename T>
void tpl_prefetch_nta_range(T* ptr, size_t n_elems)
{
	const char* p = reinterpret_cast<const char*>(ptr);
	const char* end = p + n_elems * sizeof(T);
	for (; p < end; p += 64)
		tpl_prefetch_nta(p);
}

#endif