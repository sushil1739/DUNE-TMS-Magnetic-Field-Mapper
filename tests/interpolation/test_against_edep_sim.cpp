#include "EDepSimInterpolator.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

using Grid =
    std::vector<std::vector<std::vector<double>>>;

double kernel(double s) {
    const double z = std::abs(s);

    if (z < 1.0)
        return 1.0 + 0.5*z*z*(3.0*z-5.0);

    if (z > 1.0 && z < 2.0)
        return 2.0-z*(4.0+0.5*z*(z-5.0));

    return 0.0;
}

double clamped(
    const Grid& g,
    double x, double y, double z
) {
    const int nx = static_cast<int>(g.size());
    const int ny = static_cast<int>(g[0].size());
    const int nz = static_cast<int>(g[0][0].size());

    const int ix = static_cast<int>(std::floor(x));
    const int iy = static_cast<int>(std::floor(y));
    const int iz = static_cast<int>(std::floor(z));

    double result = 0.0;

    for (int i = ix-1; i <= ix+2; ++i)
    for (int j = iy-1; j <= iy+2; ++j)
    for (int k = iz-1; k <= iz+2; ++k) {
        const int a = std::clamp(i,0,nx-1);
        const int b = std::clamp(j,0,ny-1);
        const int c = std::clamp(k,0,nz-1);

        result += g[a][b][c]
                * kernel(x-i)
                * kernel(y-j)
                * kernel(z-k);
    }

    return result;
}

int main() {
    constexpr int N = 12;
    Grid constant(
        N, std::vector<std::vector<double>>(
            N, std::vector<double>(N,1.25)
        )
    );

    Grid varying = constant;

    for (int i=0;i<N;++i)
    for (int j=0;j<N;++j)
    for (int k=0;k<N;++k)
        varying[i][j][k] =
            0.2 + 0.03*i + 0.02*j + 0.01*k;

    EDepSim::Cubic original;

    const double positions[] = {
        -0.5,0.0,0.5,1.5,2.25,
        5.5,8.75,9.5,10.5,11.0,11.5
    };

    int total = 0;
    int failures = 0;
    int baseline_differences = 0;

    for (double x : positions)
    for (double y : positions)
    for (double z : positions) {
        ++total;

        const double fixed = clamped(constant,x,y,z);

        if (std::abs(fixed-1.25) > 1e-10)
            ++failures;

        const double before = original.interpolate(
            x,y,z,constant,
            1.0,1.0,1.0,
            0.0,0.0,0.0
        );

        if (std::abs(before-fixed) > 1e-10)
            ++baseline_differences;
    }

    // Interior comparison directly against original Edep-sim.
    for (double x : {2.25,5.5,8.75})
    for (double y : {2.25,5.5,8.75})
    for (double z : {2.25,5.5,8.75}) {
        ++total;

        const double before = original.interpolate(
            x,y,z,varying,
            1.0,1.0,1.0,
            0.0,0.0,0.0
        );

        const double after = clamped(varying,x,y,z);

        if (std::abs(before-after) > 1e-10)
            ++failures;
    }

    const double before = original.interpolate(
        5.0,5.0,0.5,constant,
        1.0,1.0,1.0,
        0.0,0.0,0.0
    );

    const double after = clamped(
        constant,5.0,5.0,0.5
    );

    std::cout
        << "Tests: " << total << "\n"
        << "Failures: " << failures << "\n"
        << "Baseline differences: "
        << baseline_differences << "\n"
        << "Original at Z=0.5: " << before << "\n"
        << "Clamped at Z=0.5: " << after << "\n";

    if (failures != 0 ||
        baseline_differences == 0 ||
        std::abs(before-1.328125) > 1e-10 ||
        std::abs(after-1.25) > 1e-10) {
        std::cerr << "FAIL\n";
        return 1;
    }

    std::cout
        << "PASS: comparison with original Edep-sim\n";
}
