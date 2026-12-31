"""Time one and four simultaneous recoil matrix products in the same Cling process.

Use the nominal recoil matrix sizes. Synthetic inputs isolate memory reuse.
"""

import ROOT

import wremnants.production  # noqa: F401

assert ROOT.gInterpreter.Declare(r"""
#include "recoil_native.hpp"
#include <chrono>
namespace test_batch {
#if defined(__x86_64__)
__attribute__((target("avx512f,fma")))
void four_avx512(const double* g, const double* v, double* out, size_t n) {
    // Keep the 4x32 result tile in registers and reuse each row across events.
    size_t j=0;
    for (;j+32<=n;j+=32) {
        __m512d acc[4][4]{};
        for (size_t i=0;i<n;++i) {
            const double *row=v+i*n+j;
            __m512d x[4];
            #pragma unroll
            for(int l=0;l<4;++l) x[l]=_mm512_loadu_pd(row+8*l);
            #pragma unroll
            for(int k=0;k<4;++k) {
                __m512d a=_mm512_set1_pd(g[k*n+i]);
                #pragma unroll
                for(int l=0;l<4;++l) acc[k][l]=_mm512_fmadd_pd(a,x[l],acc[k][l]);
            }
        }
        for(int k=0;k<4;++k)
            for(int l=0;l<4;++l) _mm512_storeu_pd(out+k*n+j+8*l,acc[k][l]);
    }
    for (;j<n;j+=8) {
        __m512d acc[4]{};
        const auto mask=(__mmask8)((1u<<std::min(n-j,size_t(8)))-1);
        for(size_t i=0;i<n;++i) {
            __m512d x=_mm512_maskz_loadu_pd(mask,v+i*n+j);
            #pragma unroll
            for(int k=0;k<4;++k)
                acc[k]=_mm512_fmadd_pd(_mm512_set1_pd(g[k*n+i]),x,acc[k]);
        }
        for(int k=0;k<4;++k) _mm512_mask_storeu_pd(out+k*n+j,mask,acc[k]);
    }
}
#endif
void run(size_t n) {
    using namespace wrem::recoil_simd_detail;
    constexpr size_t batch = 4;
    std::vector<double> g(batch*n), v(n*n), out(batch*n), reference(batch*n);
    for (size_t i=0; i<g.size(); ++i) g[i]=std::sin(0.01*i);
    for (size_t i=0; i<v.size(); ++i) v[i]=std::cos(0.13*i);
    auto one = [&] {
      for (size_t i=0; i<batch; ++i)
        row_gemv_fast(g.data()+i*n,v.data(),reference.data()+i*n,n,n);
    };
    auto four = [&] {
#if defined(__x86_64__)
      if(detect_simd_level()==2) return four_avx512(g.data(),v.data(),out.data(),n);
#endif
      std::fill(out.begin(),out.end(),0.);
      for (size_t i=0; i<n; ++i) {
        const double * __restrict__ row = v.data()+i*n;
        double * __restrict__ dst = out.data();
        const double a=g[i], b=g[n+i], c=g[2*n+i], d=g[3*n+i];
        for (size_t j=0; j<n; ++j) {
          double x=row[j];
          dst[j]+=a*x; dst[n+j]+=b*x; dst[2*n+j]+=c*x; dst[3*n+j]+=d*x;
        }
      }
    };
    one(); four();
    double err=0.;
    for(size_t i=0;i<out.size();++i) err=std::max(err,std::abs(out[i]-reference[i]));
    if (!(err<1e-10)) throw std::runtime_error("batch mismatch");
    auto time = [&](auto f) {
      auto t=std::chrono::steady_clock::now();
      for (int i=0;i<1000;++i) { f(); asm volatile("" ::: "memory"); }
      return std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count()/4000.;
    };
    std::cout << "dimension " << n << " simd " << detect_simd_level() << " error " << err << std::endl;
    for (int i=0;i<3;++i)
      std::cout << "us per event, scalar call " << time(one) << " batch of four " << time(four) << std::endl;
}
}
""")
for n in (350, 400):
    ROOT.test_batch.run(n)
