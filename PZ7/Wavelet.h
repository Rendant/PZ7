#pragma once
#include <complex>
#include <vector>

struct Parents {
    std::vector<std::complex<double>> u, v;
};

struct Coefficients {
    std::vector<std::complex<double>> x, y;  // <z, psi_{-j,k}> и <z, phi_{-j,k}>
};

struct Projections {
    std::vector<std::complex<double>> P, Q;  // Приближение и детали на уровне -j
    std::vector<std::complex<double>> combine() const;
};

struct Stage {
    int j;
    std::vector<std::complex<double>> f, g;

    Coefficients analysis(const std::vector<std::complex<double>>& z) const;
    Projections synthesis(const Coefficients& coefficients) const;
};

class Wavelet {
public:
    virtual const char* name() const = 0;
    std::vector<Stage> buildStages(int N, int p) const;

protected:
    virtual Parents parentFilters(int N) const = 0;
};

class Haar : public Wavelet {
public:
    const char* name() const override { return "Хаар"; }
protected:
    Parents parentFilters(int N) const override;
};

class Shannon : public Wavelet {
public:
    const char* name() const override { return "Шеннон"; }
protected:
    Parents parentFilters(int N) const override;
};

class Daubechies6 : public Wavelet {
public:
    const char* name() const override { return "Добеши D6"; }
protected:
    Parents parentFilters(int N) const override;
};
