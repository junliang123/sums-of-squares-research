#pragma once

// Both fields have the same parity lattice and h=(1+sqrt(3))*sqrt(s)/2.
#ifdef FIELD_3_14
constexpr int field_s = 14;
constexpr int delta_numerator = 169;
constexpr int delta_denominator = 200704;
#else
constexpr int field_s = 10;
constexpr int delta_numerator = 1;
constexpr int delta_denominator = 1600;
#endif
