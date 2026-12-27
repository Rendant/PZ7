#include "Wavelet.h"
#include "Fourier.h"

#include <cmath>

namespace {

// циклическая свёртка через БПФ
std::vector<std::complex<double>> circularConvolution(const std::vector<std::complex<double>>& a, const std::vector<std::complex<double>>& b)
{

    std::vector<std::complex<double>> A, B, result;
    FFT(a, A);
    FFT(b, B);
    for (std::size_t k = 0; k < A.size(); ++k) {
        A[k] *= B[k];
    }
    IFFT(A, result);
    return result;
}

// оператор сдвига
std::vector<std::complex<double>> conjugateReverse(const std::vector<std::complex<double>>& z)
{
    std::size_t N = z.size();
    std::vector<std::complex<double>> result(N);
    for (std::size_t n = 0; n < N; ++n)
        result[n] = std::conj(z[(N - n) % N]);
    return result;
}

// оператор сгущающей выборки
std::vector<std::complex<double>> downsample(int j, const std::vector<std::complex<double>>& z)
{
    int step = 1 << j;
    std::vector<std::complex<double>> result(z.size() / step);
    for (std::size_t k = 0; k < result.size(); ++k)
        result[k] = z[k * step];
    return result;
}

// оператор разрежающей выборки
std::vector<std::complex<double>> upsample(int j, const std::vector<std::complex<double>>& z)
{
    int step = 1 << j;
    std::vector<std::complex<double>> result(z.size() * step);
    for (std::size_t k = 0; k < z.size(); ++k)
        result[k * step] = z[k];
    return result;
}
}

std::vector<Stage> Wavelet::buildStages(int N, int p) const
{
    Parents w = parentFilters(N);
    std::vector<Stage> stages;
    stages.push_back({ 1, w.v, w.u });
    for (int j = 2; j <= p; ++j) {
        int M = N >> (j - 1);
        std::vector<std::complex<double>> u(M), v(M);
        for (int n = 0; n < N; ++n) {
            u[n % M] += w.u[n];
            v[n % M] += w.v[n];
        }
        const std::vector<std::complex<double>>& g = stages.back().g;
        stages.push_back({ j, circularConvolution(g, upsample(j - 1, v)), circularConvolution(g, upsample(j - 1, u)) });
    }
    return stages;
}

Coefficients Stage::analysis(const std::vector<std::complex<double>>& z) const
{
    Coefficients result;
    result.x = downsample(j, circularConvolution(z, conjugateReverse(f)));
    result.y = downsample(j, circularConvolution(z, conjugateReverse(g)));
    return result;
}

Projections Stage::synthesis(const Coefficients& c) const
{
    Projections result;
    result.P = circularConvolution(g, upsample(j, c.y));
    result.Q = circularConvolution(f, upsample(j, c.x));
    return result;
}

std::vector<std::complex<double>> Projections::combine() const
{
    std::vector<std::complex<double>> result(P.size());
    for (std::size_t n = 0; n < P.size(); ++n)
        result[n] = P[n] + Q[n];  // P_{-j+1} = P_{-j} + Q_{-j}
    return result;
}
