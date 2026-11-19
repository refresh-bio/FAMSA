#pragma once

#include <refresh/vector_functions/lib/vector_functions.hpp>
#include <refresh/vector_functions/lib/functions/lcs_bp.hpp>

VECTOR_CLASS(SIMDFunctions,
    refresh::simd::lcs_bp_mixin
);
