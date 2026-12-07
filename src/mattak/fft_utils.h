#pragma once
#include <vector>
#include <complex>

using Cplx = std::complex<double>;

// FFT primitives
std::vector<Cplx> rfft(const std::vector<double>& x);
std::vector<double> irfft(const std::vector<Cplx>& spec, int n);

