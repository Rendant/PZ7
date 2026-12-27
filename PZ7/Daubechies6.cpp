#include "Wavelet.h"

#include <cmath>

Parents Daubechies6::parentFilters(int N) const
{
    Parents w{ std::vector<std::complex<double>>(N), std::vector<std::complex<double>>(N) };
    double a = 1 - std::sqrt(10.0);
    double b = 1 + std::sqrt(10.0);
    double c = std::sqrt(5 + 2 * std::sqrt(10.0));
    double s = std::sqrt(2.0) / 32;

    w.u[0] = s * (b + c);
    w.u[1] = s * (2 * a + 3 * b + 3 * c);
    w.u[2] = s * (6 * a + 4 * b + 2 * c);
    w.u[3] = s * (6 * a + 4 * b - 2 * c);
    w.u[4] = s * (2 * a + 3 * b - 3 * c);
    w.u[5] = s * (b - c);

    w.v[0] = -w.u[1];
    w.v[1] = w.u[0];
    w.v[N - 1] = w.u[2];
    w.v[N - 2] = -w.u[3];
    w.v[N - 3] = w.u[4];
    w.v[N - 4] = -w.u[5];
    return w;
}
