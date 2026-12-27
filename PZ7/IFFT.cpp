#include "Fourier.h"

#include <algorithm>

void IFFT(const std::vector<std::complex<double>>& data, std::vector<std::complex<double>>& result)
{
    FFT(data, result);
    if (result.empty()) {
        return;
    }

    // Индекс (N - j) % N меняет знак в показателе экспоненты ДПФ.
    std::reverse(result.begin() + 1, result.end());
    const double n = static_cast<double>(result.size());
    for (std::complex<double>& value : result) {
        value /= n;
    }
}
