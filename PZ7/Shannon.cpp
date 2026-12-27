#include "Wavelet.h"
#include "Fourier.h"

#include <cmath>

Parents Shannon::parentFilters(int N) const
{
    Parents w{ std::vector<std::complex<double>>(N), std::vector<std::complex<double>>(N) };
    w.u[0] = w.v[0] = 1 / std::sqrt(2.0);
    for (int n = 1; n < N; ++n) {
        const double angle = pi * n / N;
        const double factor = std::sqrt(2.0) / N * std::sin(pi * n / 2) / std::sin(angle);
        w.u[n] = factor * std::polar(1.0, -angle);
        w.v[n] = (n % 2 == 0 ? 1.0 : -1.0) * w.u[n];
    }
    return w;
}
