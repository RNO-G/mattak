#include "mattak/fft_utils.h"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <fftw3.h>


std::vector<Cplx> rfft(const std::vector<double>& x)
{
    const int n = static_cast<int>(x.size());
    std::vector<double> in(n);
    std::copy(x.begin(), x.end(), in.begin());

    fftw_complex* out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * (n / 2 + 1));
    fftw_plan p = fftw_plan_dft_r2c_1d(n, in.data(), out, FFTW_ESTIMATE);

    fftw_execute(p);

    std::vector<Cplx> spec(n / 2 + 1);
    for (int k = 0; k < n / 2 + 1; ++k) {
        spec[k] = { out[k][0], out[k][1] };
    }

    fftw_destroy_plan(p);
    fftw_free(out);
    return spec;
}

std::vector<double> irfft(const std::vector<Cplx>& spec, int n)
{
    std::vector<double> out(n);

    fftw_complex* in = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * (n / 2 + 1));
    for (int k = 0; k < n / 2 + 1; ++k) {
        in[k][0] = spec[k].real();
        in[k][1] = spec[k].imag();
    }

    fftw_plan p = fftw_plan_dft_c2r_1d(n, in, out.data(), FFTW_ESTIMATE);
    fftw_execute(p);

    for (int i = 0; i < n; ++i) out[i] /= n;

    fftw_destroy_plan(p);
    fftw_free(in);
    return out;
}

