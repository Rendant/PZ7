#include "Wavelet.h"

#include <cmath>

Parents Haar::parentFilters(int N) const
{
    Parents w{ std::vector<std::complex<double>>(N), std::vector<std::complex<double>>(N) };
    double h = 1 / std::sqrt(2.0);
    w.u[0] = h;
    w.u[1] = h;
    w.v[0] = h;
    w.v[1] = -h;
    return w;
}
