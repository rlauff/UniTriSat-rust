/* 32x32->64 multiply and 64/32 divide for GMP's generic C code on wasm32. */
#ifndef UNITRISAT_GMP_WASM32_H
#define UNITRISAT_GMP_WASM32_H
#define umul_ppmm(w1, w0, u, v)                                                \
  do {                                                                         \
    unsigned long long ut_p = (unsigned long long)(u) * (v);                   \
    (w1) = (mp_limb_t)(ut_p >> 32);                                            \
    (w0) = (mp_limb_t)ut_p;                                                    \
  } while (0)
#define udiv_qrnnd(q, r, n1, n0, d)                                            \
  do {                                                                         \
    unsigned long long ut_n = ((unsigned long long)(n1) << 32) | (n0);         \
    mp_limb_t ut_d = (d);                                                      \
    (q) = (mp_limb_t)(ut_n / ut_d);                                            \
    (r) = (mp_limb_t)(ut_n % ut_d);                                            \
  } while (0)
#endif
