#include "Fourier.h"
#include "Wavelet.h"

#include <clocale>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace {

// запись одного графика в строку CSV
void saveRow(std::ofstream& csv, const std::vector<std::complex<double>>& values)
{
    for (std::size_t k = 0; k < values.size(); ++k) {
        if (k > 0) {
            csv << ',';
        }
        csv << values[k].real();
    }
    csv << '\n';
}

// разложение и восстановление в одном базисе
void processSignal(std::ofstream& csv, const std::vector<std::complex<double>>& original, const std::vector<Stage>& stages)
{
    for (const Stage& stage : stages) {
        const Coefficients coefficients = stage.analysis(original);
        const Projections result = stage.synthesis(coefficients);

        saveRow(csv, coefficients.x);
        saveRow(csv, coefficients.y);
        saveRow(csv, result.combine());
    }
}
}

int main()
{
    std::setlocale(LC_ALL, "");

    // Параметры
    const int n = 11;
    const int N = 1 << n;
    const int p = 4;
    const double A = 2.49, B = 0.16;
    const int w1 = 3, w2 = 199;
    const double phase = pi / 4.0;
    std::vector<std::complex<double>> original(N);

    // Фильтры для обоих сигналов
    const auto haar = Haar().buildStages(N, p);
    const auto shannon = Shannon().buildStages(N, p);
    const auto d6 = Daubechies6().buildStages(N, p);

    std::ofstream csv("results.csv");
    if (!csv) {
        std::cerr << "Не удалось открыть файл\n";
        return 1;
    }
    csv << std::setprecision(17);

    // Кусочно-постоянный сигнал
    for (int j = N / 4; j <= N / 2; ++j) {
        original[j] = A + B * std::cos(w2 * (2.0 * pi * j / N));
    }
    for (int j = 3 * N / 4 + 1; j < N; ++j) {
        original[j] = A + B * std::cos(w2 * (2.0 * pi * j / N));
    }

    saveRow(csv, original);
    processSignal(csv, original, haar);
    processSignal(csv, original, shannon);
    processSignal(csv, original, d6);

    // Гармонический сигнал
    for (int j = 0; j < N; ++j) {
        const double t = 2.0 * pi * j / N;
        original[j] = A * std::cos(w1 * t + phase) + B * std::cos(w2 * t);
    }

    saveRow(csv, original);
    processSignal(csv, original, haar);
    processSignal(csv, original, shannon);
    processSignal(csv, original, d6);

    csv.close();
    if (!csv) {
        std::cerr << "Ошибка записи файла\n";
        return 1;
    }
}
